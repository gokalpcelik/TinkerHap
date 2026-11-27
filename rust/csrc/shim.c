/*
 * Thin C layer over htslib for the TinkerHap port.
 *
 * Everything that needs htslib struct layouts or macros lives here, so the Rust
 * side only deals with opaque pointers and plain values.
 */
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#include <htslib/bgzf.h>
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <htslib/tbx.h>
#include <htslib/thread_pool.h>
#include <htslib/vcf.h>

/* ------------------------------------------------------------------------- */
/* Thread pool                                                               */

htsThreadPool *thk_pool_new(int n) {
    htsThreadPool *p = calloc(1, sizeof(*p));
    if (!p) return NULL;
    p->pool = hts_tpool_init(n);
    if (!p->pool) {
        free(p);
        return NULL;
    }
    return p;
}

void thk_pool_free(htsThreadPool *p) {
    if (!p) return;
    hts_tpool_destroy(p->pool);
    free(p);
}

/* ------------------------------------------------------------------------- */
/* VCF / BCF reading                                                         */

typedef struct {
    htsFile *fp;
    bcf_hdr_t *hdr;
    tbx_t *tbx;
    hts_idx_t *idx;
    hts_itr_t *itr;
    kstring_t line;
    int32_t *gt;
    int ngt;
    int32_t *ints;
    int nints;
} thk_vcfr;

void thk_vcfr_close(thk_vcfr *r) {
    if (!r) return;
    if (r->itr) hts_itr_destroy(r->itr);
    if (r->tbx) tbx_destroy(r->tbx);
    if (r->idx) hts_idx_destroy(r->idx);
    if (r->hdr) bcf_hdr_destroy(r->hdr);
    if (r->fp) hts_close(r->fp);
    free(r->line.s);
    free(r->gt);
    free(r->ints);
    free(r);
}

thk_vcfr *thk_vcfr_open(const char *path) {
    thk_vcfr *r = calloc(1, sizeof(*r));
    if (!r) return NULL;
    r->fp = hts_open(path, "r");
    if (!r->fp) goto fail;
    if (r->fp->format.format != vcf && r->fp->format.format != bcf) goto fail;
    r->hdr = bcf_hdr_read(r->fp);
    if (!r->hdr) goto fail;
    return r;
fail:
    thk_vcfr_close(r);
    return NULL;
}

/* Load the .tbi / .csi index. Returns 0 on success. */
int thk_vcfr_load_index(thk_vcfr *r, const char *path) {
    if (r->fp->format.format == bcf) {
        r->idx = bcf_index_load(path);
        return r->idx ? 0 : -1;
    }
    if (r->fp->format.compression != bgzf) return -1;
    r->tbx = tbx_index_load(path);
    return r->tbx ? 0 : -1;
}

bcf_hdr_t *thk_vcfr_hdr(thk_vcfr *r) { return r->hdr; }

/* 0 = ok, -1 = contig not in header, -2 = no index loaded. */
int thk_vcfr_query(thk_vcfr *r, const char *contig, int64_t beg, int64_t end) {
    if (r->itr) {
        hts_itr_destroy(r->itr);
        r->itr = NULL;
    }
    int rid = bcf_hdr_name2id(r->hdr, contig);
    if (rid < 0) return -1;
    if (r->tbx) {
        int tid = tbx_name2id(r->tbx, contig);
        if (tid >= 0) r->itr = tbx_itr_queryi(r->tbx, tid, beg, end);
    } else if (r->idx) {
        r->itr = bcf_itr_queryi(r->idx, rid, beg, end);
    } else {
        return -2;
    }
    /* A NULL iterator means there is nothing to return. */
    return 0;
}

/* 1 = got a record, 0 = end, negative = error. */
int thk_vcfr_next(thk_vcfr *r, bcf1_t *rec) {
    if (!r->itr) return 0;
    if (r->tbx) {
        int ret = tbx_itr_next(r->fp, r->tbx, r->itr, &r->line);
        if (ret == -1) return 0;
        if (ret < -1) return -2;
        if (vcf_parse(&r->line, r->hdr, rec) < 0) return -3;
    } else {
        int ret = bcf_itr_next(r->fp, r->itr, rec);
        if (ret == -1) return 0;
        if (ret < -1) return -2;
    }
    if (bcf_unpack(rec, BCF_UN_ALL) < 0) return -4;
    return 1;
}

/* ------------------------------------------------------------------------- */
/* VCF header                                                                */

int thk_hdr_has_format(bcf_hdr_t *h, const char *tag) {
    int id = bcf_hdr_id2int(h, BCF_DT_ID, tag);
    return id >= 0 && bcf_hdr_idinfo_exists(h, BCF_HL_FMT, id);
}

int thk_hdr_add_line(bcf_hdr_t *h, const char *line) {
    if (bcf_hdr_append(h, line) != 0) return -1;
    return bcf_hdr_sync(h);
}

const char *thk_hdr_sample_name(bcf_hdr_t *h, int i) {
    return i >= 0 && i < bcf_hdr_nsamples(h) ? h->samples[i] : NULL;
}

int thk_hdr_sample_index(bcf_hdr_t *h, const char *name) {
    return bcf_hdr_id2int(h, BCF_DT_SAMPLE, name);
}

int thk_hdr_ncontigs(bcf_hdr_t *h) { return h->n[BCF_DT_CTG]; }

const char *thk_hdr_contig_name(bcf_hdr_t *h, int i) {
    return h->id[BCF_DT_CTG][i].key;
}

/* Contig length, 0 if the header gives none, -1 if the contig is unknown. */
int64_t thk_hdr_contig_len(bcf_hdr_t *h, const char *name) {
    int rid = bcf_hdr_name2id(h, name);
    if (rid < 0 || !h->id[BCF_DT_CTG][rid].val) return -1;
    return (int64_t) h->id[BCF_DT_CTG][rid].val->info[0];
}

/* ------------------------------------------------------------------------- */
/* VCF records                                                               */

bcf1_t *thk_rec_new(void) { return bcf_init(); }
void thk_rec_free(bcf1_t *rec) { bcf_destroy(rec); }
int64_t thk_rec_pos(const bcf1_t *rec) { return (int64_t) rec->pos + 1; }
int thk_rec_qual_is_zero(const bcf1_t *rec) { return rec->qual == 0; }
int thk_rec_n_allele(const bcf1_t *rec) { return rec->n_allele; }
const char *thk_rec_allele(const bcf1_t *rec, int i) { return rec->d.allele[i]; }
int thk_rec_n_sample(const bcf1_t *rec) { return (int) rec->n_sample; }

/* 1 if QUAL is present (stored in *qual). */
int thk_rec_qual(const bcf1_t *rec, float *qual) {
    if (bcf_float_is_missing(rec->qual)) return 0;
    *qual = rec->qual;
    return 1;
}

/* 1 if FILTER is exactly PASS (unlike bcf_has_filter, "." does not count). */
int thk_rec_is_pass(thk_vcfr *r, const bcf1_t *rec) {
    int pass = bcf_hdr_id2int(r->hdr, BCF_DT_ID, "PASS");
    return rec->d.n_flt == 1 && rec->d.flt[0] == pass;
}

/*
 * Genotype of one sample. Returns the ploidy (0 when the record has no GT) and
 * points *out at the raw htslib values. Negative on error.
 */
int thk_rec_gt(thk_vcfr *r, bcf1_t *rec, int sample, const int32_t **out) {
    if (!bcf_get_fmt(r->hdr, rec, "GT")) return 0;
    int n = bcf_get_genotypes(r->hdr, rec, &r->gt, &r->ngt);
    if (n <= 0 || rec->n_sample == 0) return 0;
    int width = n / (int) rec->n_sample;
    int32_t *v = r->gt + (size_t) sample * width;
    int ploidy = 0;
    while (ploidy < width && v[ploidy] != bcf_int32_vector_end) ploidy++;
    *out = v;
    return ploidy;
}

/*
 * Integer FORMAT value of one sample.
 * 0 = tag absent, 1 = present but missing, 2 = present (*value set), <0 error.
 */
int thk_rec_fmt_int(thk_vcfr *r, bcf1_t *rec, const char *tag, int sample, int32_t *value) {
    bcf_fmt_t *fmt = bcf_get_fmt(r->hdr, rec, tag);
    if (!fmt || !fmt->p) return 0;
    int n = bcf_get_format_int32(r->hdr, rec, tag, &r->ints, &r->nints);
    if (n < 0 || rec->n_sample == 0) return -1;
    int width = n / (int) rec->n_sample;
    if (width < 1) return 1;
    int32_t v = r->ints[(size_t) sample * width];
    if (v == bcf_int32_missing || v == bcf_int32_vector_end) return 1;
    *value = v;
    return 2;
}

/* Replace one sample's genotype with `n` raw htslib values. */
int thk_rec_set_gt(bcf_hdr_t *h, bcf1_t *rec, int sample, const int32_t *vals, int n) {
    int32_t *cur = NULL, *out = NULL;
    int ncur = 0, ret = -1;
    int nsmpl = (int) rec->n_sample;
    int got = bcf_get_genotypes(h, rec, &cur, &ncur);
    if (got <= 0 || nsmpl == 0) goto done;
    int width = got / nsmpl;
    int new_width = n > width ? n : width;
    if (nsmpl == 1) new_width = n;
    out = malloc(sizeof(*out) * (size_t) nsmpl * (size_t) new_width);
    if (!out) goto done;
    for (int s = 0; s < nsmpl; s++) {
        for (int i = 0; i < new_width; i++) {
            int32_t v = bcf_int32_vector_end;
            if (s == sample) {
                if (i < n) v = vals[i];
            } else if (i < width) {
                v = cur[(size_t) s * width + i];
            }
            out[(size_t) s * new_width + i] = v;
        }
    }
    ret = bcf_update_genotypes(h, rec, out, nsmpl * new_width);
done:
    free(cur);
    free(out);
    return ret;
}

/* Set an integer FORMAT value for one sample; other samples are preserved. */
int thk_rec_set_fmt_int(bcf_hdr_t *h, bcf1_t *rec, const char *tag, int sample,
                        int missing, int32_t value) {
    int32_t *cur = NULL;
    int ncur = 0, ret = -1;
    int nsmpl = (int) rec->n_sample;
    if (nsmpl == 0) return -1;
    int32_t v = missing ? bcf_int32_missing : value;
    bcf_fmt_t *fmt = bcf_get_fmt(h, rec, tag);
    if (!fmt || !fmt->p) {
        cur = malloc(sizeof(*cur) * (size_t) nsmpl);
        if (!cur) return -1;
        for (int s = 0; s < nsmpl; s++) cur[s] = bcf_int32_missing;
        cur[sample] = v;
        ret = bcf_update_format_int32(h, rec, tag, cur, nsmpl);
    } else {
        int got = bcf_get_format_int32(h, rec, tag, &cur, &ncur);
        if (got < nsmpl) goto done;
        int width = got / nsmpl;
        cur[(size_t) sample * width] = v;
        for (int i = 1; i < width; i++)
            cur[(size_t) sample * width + i] = bcf_int32_vector_end;
        ret = bcf_update_format_int32(h, rec, tag, cur, got);
    }
done:
    free(cur);
    return ret;
}

/* ------------------------------------------------------------------------- */
/* VCF writing                                                               */

typedef struct {
    htsFile *fp;
    bcf_hdr_t *hdr;
} thk_vcfw;

int thk_vcfw_close(thk_vcfw *w) {
    if (!w) return 0;
    int ret = 0;
    if (w->fp && hts_close(w->fp) < 0) ret = -1;
    if (w->hdr) bcf_hdr_destroy(w->hdr);
    free(w);
    return ret;
}

thk_vcfw *thk_vcfw_open(const char *path, const char *mode, const bcf_hdr_t *hdr,
                        htsThreadPool *pool) {
    thk_vcfw *w = calloc(1, sizeof(*w));
    if (!w) return NULL;
    w->hdr = bcf_hdr_dup(hdr);
    if (!w->hdr) goto fail;
    w->fp = hts_open(path, mode);
    if (!w->fp) goto fail;
    if (pool && w->fp->format.compression != no_compression)
        hts_set_thread_pool(w->fp, pool);
    if (bcf_hdr_write(w->fp, w->hdr) != 0) goto fail;
    return w;
fail:
    thk_vcfw_close(w);
    return NULL;
}

bcf_hdr_t *thk_vcfw_hdr(thk_vcfw *w) { return w->hdr; }

int thk_vcfw_write(thk_vcfw *w, bcf1_t *rec) { return bcf_write(w->fp, w->hdr, rec); }

/* A writer with a new header built from `n` meta lines and one sample. */
thk_vcfw *thk_vcfw_open_new(const char *path, const char *mode, const char *const *lines,
                            int n, const char *sample, htsThreadPool *pool) {
    thk_vcfw *w = calloc(1, sizeof(*w));
    if (!w) return NULL;
    w->hdr = bcf_hdr_init("w");
    if (!w->hdr) goto fail;
    for (int i = 0; i < n; i++)
        if (bcf_hdr_append(w->hdr, lines[i]) != 0) goto fail;
    if (bcf_hdr_add_sample(w->hdr, sample) != 0 || bcf_hdr_sync(w->hdr) != 0) goto fail;
    w->fp = hts_open(path, mode);
    if (!w->fp) goto fail;
    if (pool && w->fp->format.compression != no_compression)
        hts_set_thread_pool(w->fp, pool);
    if (bcf_hdr_write(w->fp, w->hdr) != 0) goto fail;
    return w;
fail:
    thk_vcfw_close(w);
    return NULL;
}

/* Parse one VCF data line against the writer's header and write it. */
int thk_vcfw_write_line(thk_vcfw *w, const char *line) {
    kstring_t ks = {0, 0, NULL};
    bcf1_t *rec = bcf_init();
    int ret = -1;
    if (rec && kputs(line, &ks) >= 0 && vcf_parse(&ks, w->hdr, rec) == 0 &&
        rec->errcode == 0)
        ret = bcf_write(w->fp, w->hdr, rec);
    if (rec) bcf_destroy(rec);
    free(ks.s);
    return ret;
}

/* ------------------------------------------------------------------------- */
/* Reference FASTA                                                           */

faidx_t *thk_fai_open(const char *path) { return fai_load(path); }
void thk_fai_close(faidx_t *f) { if (f) fai_destroy(f); }

/*
 * Bases of the 0-based inclusive range [beg, end], clipped to the contig.
 * The result is freed with thk_free; NULL on error or unknown contig.
 */
char *thk_fai_fetch(faidx_t *f, const char *contig, int64_t beg, int64_t end,
                    int64_t *len) {
    hts_pos_t n = 0;
    char *s = faidx_fetch_seq64(f, contig, beg, end, &n);
    if (!s || n < 0) {
        free(s);
        return NULL;
    }
    *len = (int64_t) n;
    return s;
}

void thk_free(void *p) { free(p); }

/* ------------------------------------------------------------------------- */
/* Alignment reading                                                         */

typedef struct {
    samFile *fp;
    sam_hdr_t *hdr;
    hts_idx_t *idx;
    hts_itr_t *itr;
} thk_samr;

void thk_samr_close(thk_samr *r) {
    if (!r) return;
    if (r->itr) hts_itr_destroy(r->itr);
    if (r->idx) hts_idx_destroy(r->idx);
    if (r->hdr) sam_hdr_destroy(r->hdr);
    if (r->fp) sam_close(r->fp);
    free(r);
}

thk_samr *thk_samr_open(const char *path, const char *reference) {
    thk_samr *r = calloc(1, sizeof(*r));
    if (!r) return NULL;
    r->fp = sam_open(path, "r");
    if (!r->fp) goto fail;
    if (reference && r->fp->format.format == cram &&
        hts_set_opt(r->fp, CRAM_OPT_REFERENCE, reference) != 0)
        goto fail;
    r->hdr = sam_hdr_read(r->fp);
    if (!r->hdr) goto fail;
    return r;
fail:
    thk_samr_close(r);
    return NULL;
}

/* Restrict CRAM decoding to the fields phasing needs. No effect on BAM. */
int thk_samr_phasing_fields_only(thk_samr *r, int with_qual) {
    if (r->fp->format.format != cram) return 0;
    int fields = SAM_QNAME | SAM_FLAG | SAM_RNAME | SAM_POS | SAM_MAPQ | SAM_CIGAR |
                 SAM_RNEXT | SAM_PNEXT | SAM_TLEN | SAM_SEQ;
    if (with_qual) fields |= SAM_QUAL;
    if (hts_set_opt(r->fp, CRAM_OPT_REQUIRED_FIELDS, fields) != 0) return -1;
    if (hts_set_opt(r->fp, CRAM_OPT_DECODE_MD, 0) != 0) return -1;
    return 0;
}

int thk_samr_load_index(thk_samr *r, const char *path) {
    r->idx = sam_index_load(r->fp, path);
    return r->idx ? 0 : -1;
}

int thk_samr_tid(thk_samr *r, const char *name) { return sam_hdr_name2tid(r->hdr, name); }

int64_t thk_samr_tid_len(thk_samr *r, int tid) { return (int64_t) sam_hdr_tid2len(r->hdr, tid); }

int thk_samr_query(thk_samr *r, int tid, int64_t beg, int64_t end) {
    if (r->itr) hts_itr_destroy(r->itr);
    r->itr = sam_itr_queryi(r->idx, tid, beg, end);
    return r->itr ? 0 : -1;
}

/* >= 0 record read, -1 end of data, < -1 error. */
int thk_samr_next(thk_samr *r, bam1_t *b) {
    if (r->itr) return sam_itr_next(r->fp, r->itr, b);
    return sam_read1(r->fp, r->hdr, b);
}

/* ------------------------------------------------------------------------- */
/* Alignment records                                                         */

typedef struct {
    int64_t pos;
    int64_t endpos;
    const char *qname;
    const uint32_t *cigar;
    const uint8_t *seq;
    const uint8_t *qual;
    uint32_t n_cigar;
    int32_t l_qseq;
    uint16_t flag;
    uint8_t mapq;
} thk_bam_view;

bam1_t *thk_bam_new(void) { return bam_init1(); }
void thk_bam_free(bam1_t *b) { bam_destroy1(b); }

void thk_bam_get_view(const bam1_t *b, thk_bam_view *v) {
    v->pos = b->core.pos;
    v->endpos = bam_endpos(b);
    v->qname = bam_get_qname(b);
    v->cigar = bam_get_cigar(b);
    v->seq = bam_get_seq(b);
    v->qual = bam_get_qual(b);
    v->n_cigar = b->core.n_cigar;
    v->l_qseq = b->core.l_qseq;
    v->flag = b->core.flag;
    v->mapq = b->core.qual;
}

/*
 * Mirror pysam's set_tag: drop an existing tag, then append the value using the
 * smallest unsigned type that holds it.
 */
int thk_bam_set_tag_uint(bam1_t *b, const char *tag, uint32_t value) {
    uint8_t *old = bam_aux_get(b, tag);
    if (old && bam_aux_del(b, old) != 0) return -1;
    uint8_t buf[4];
    char type;
    int len;
    if (value <= UINT8_MAX) {
        type = 'C';
        len = 1;
    } else if (value <= UINT16_MAX) {
        type = 'S';
        len = 2;
    } else {
        type = 'I';
        len = 4;
    }
    for (int i = 0; i < len; i++) buf[i] = (uint8_t) (value >> (8 * i));
    return bam_aux_append(b, tag, type, len, buf);
}

/* ------------------------------------------------------------------------- */
/* Alignment writing: headerless-capable BGZF stream for BAM                 */

BGZF *thk_bgzf_open(const char *path, const char *mode) { return bgzf_open(path, mode); }
int thk_bgzf_close(BGZF *f) { return bgzf_close(f); }
/* Compress this stream on the shared pool. */
int thk_bgzf_set_pool(BGZF *f, htsThreadPool *p) { return bgzf_thread_pool(f, p->pool, 0); }
int thk_bgzf_write_hdr(BGZF *f, const thk_samr *r) { return bam_hdr_write(f, r->hdr); }
int thk_bgzf_write_bam(BGZF *f, const bam1_t *b) { return bam_write1(f, b) < 0 ? -1 : 0; }
/* >= 0 record read, -1 end of data, < -1 error. */
int thk_bgzf_read_bam(BGZF *f, bam1_t *b) { return bam_read1(f, b); }

/* ------------------------------------------------------------------------- */
/* Alignment writing: SAM/BAM/CRAM file                                      */

typedef struct {
    samFile *fp;
    sam_hdr_t *hdr;
} thk_samw;

int thk_samw_close(thk_samw *w) {
    if (!w) return 0;
    int ret = 0;
    if (w->fp && sam_close(w->fp) < 0) ret = -1;
    if (w->hdr) sam_hdr_destroy(w->hdr);
    free(w);
    return ret;
}

thk_samw *thk_samw_open_cram(const char *path, const thk_samr *tmpl, const char *reference,
                             htsThreadPool *pool) {
    thk_samw *w = calloc(1, sizeof(*w));
    if (!w) return NULL;
    w->hdr = sam_hdr_dup(tmpl->hdr);
    if (!w->hdr) goto fail;
    w->fp = sam_open(path, "wc");
    if (!w->fp) goto fail;
    if (reference && hts_set_opt(w->fp, CRAM_OPT_REFERENCE, reference) != 0) goto fail;
    /* Keep MD and NM exactly as they appear in the input. */
    if (hts_set_opt(w->fp, CRAM_OPT_STORE_MD, 1) != 0) goto fail;
    if (hts_set_opt(w->fp, CRAM_OPT_STORE_NM, 1) != 0) goto fail;
    if (pool) hts_set_thread_pool(w->fp, pool);
    if (sam_hdr_write(w->fp, w->hdr) != 0) goto fail;
    return w;
fail:
    thk_samw_close(w);
    return NULL;
}

int thk_samw_write(thk_samw *w, const bam1_t *b) {
    return sam_write1(w->fp, w->hdr, b) < 0 ? -1 : 0;
}
