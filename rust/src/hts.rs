//! Safe wrappers around the C shim in `csrc/shim.c`.

use anyhow::{anyhow, bail, Context, Result};
use std::ffi::{CStr, CString};
use std::os::raw::{c_char, c_int};
use std::path::Path;
use std::ptr::{self, NonNull};

mod ffi {
    use std::os::raw::{c_char, c_int};

    macro_rules! opaque {
        ($($name:ident),*) => { $(#[repr(C)] pub struct $name { _p: [u8; 0] })* };
    }
    opaque!(Pool, VcfR, VcfW, Hdr, Rec, SamR, SamW, Bam, Bgzf, Fai);

    #[repr(C)]
    pub struct BamView {
        pub pos: i64,
        pub endpos: i64,
        pub qname: *const c_char,
        pub cigar: *const u32,
        pub seq: *const u8,
        pub qual: *const u8,
        pub n_cigar: u32,
        pub l_qseq: i32,
        pub flag: u16,
        pub mapq: u8,
    }

    extern "C" {
        pub fn thk_rec_qual(rec: *const Rec, qual: *mut f32) -> c_int;
        pub fn thk_rec_is_pass(r: *mut VcfR, rec: *const Rec) -> c_int;
        pub fn thk_hdr_sample_name(h: *mut Hdr, i: c_int) -> *const c_char;
        pub fn thk_vcfw_open_new(
            path: *const c_char,
            mode: *const c_char,
            lines: *const *const c_char,
            n: c_int,
            sample: *const c_char,
            pool: *mut Pool,
        ) -> *mut VcfW;
        pub fn thk_vcfw_write_line(w: *mut VcfW, line: *const c_char) -> c_int;
        pub fn thk_fai_open(path: *const c_char) -> *mut Fai;
        pub fn thk_fai_close(f: *mut Fai);
        pub fn thk_fai_fetch(
            f: *mut Fai,
            contig: *const c_char,
            beg: i64,
            end: i64,
            len: *mut i64,
        ) -> *mut c_char;
        pub fn thk_free(p: *mut std::os::raw::c_void);

        pub fn thk_pool_new(n: c_int) -> *mut Pool;
        pub fn thk_pool_free(p: *mut Pool);

        pub fn thk_vcfr_open(path: *const c_char) -> *mut VcfR;
        pub fn thk_vcfr_close(r: *mut VcfR);
        pub fn thk_vcfr_load_index(r: *mut VcfR, path: *const c_char) -> c_int;
        pub fn thk_vcfr_hdr(r: *mut VcfR) -> *mut Hdr;
        pub fn thk_vcfr_query(r: *mut VcfR, contig: *const c_char, beg: i64, end: i64) -> c_int;
        pub fn thk_vcfr_next(r: *mut VcfR, rec: *mut Rec) -> c_int;

        pub fn thk_hdr_has_format(h: *mut Hdr, tag: *const c_char) -> c_int;
        pub fn thk_hdr_add_line(h: *mut Hdr, line: *const c_char) -> c_int;
        pub fn thk_hdr_sample_index(h: *mut Hdr, name: *const c_char) -> c_int;
        pub fn thk_hdr_ncontigs(h: *mut Hdr) -> c_int;
        pub fn thk_hdr_contig_name(h: *mut Hdr, i: c_int) -> *const c_char;
        pub fn thk_hdr_contig_len(h: *mut Hdr, name: *const c_char) -> i64;

        pub fn thk_rec_new() -> *mut Rec;
        pub fn thk_rec_free(rec: *mut Rec);
        pub fn thk_rec_pos(rec: *const Rec) -> i64;
        pub fn thk_rec_qual_is_zero(rec: *const Rec) -> c_int;
        pub fn thk_rec_n_allele(rec: *const Rec) -> c_int;
        pub fn thk_rec_allele(rec: *const Rec, i: c_int) -> *const c_char;
        pub fn thk_rec_n_sample(rec: *const Rec) -> c_int;
        pub fn thk_rec_gt(
            r: *mut VcfR,
            rec: *mut Rec,
            sample: c_int,
            out: *mut *const i32,
        ) -> c_int;
        pub fn thk_rec_fmt_int(
            r: *mut VcfR,
            rec: *mut Rec,
            tag: *const c_char,
            sample: c_int,
            value: *mut i32,
        ) -> c_int;
        pub fn thk_rec_set_gt(
            h: *mut Hdr,
            rec: *mut Rec,
            sample: c_int,
            vals: *const i32,
            n: c_int,
        ) -> c_int;
        pub fn thk_rec_set_fmt_int(
            h: *mut Hdr,
            rec: *mut Rec,
            tag: *const c_char,
            sample: c_int,
            missing: c_int,
            value: i32,
        ) -> c_int;

        pub fn thk_vcfw_open(
            path: *const c_char,
            mode: *const c_char,
            hdr: *const Hdr,
            pool: *mut Pool,
        ) -> *mut VcfW;
        pub fn thk_vcfw_close(w: *mut VcfW) -> c_int;
        pub fn thk_vcfw_hdr(w: *mut VcfW) -> *mut Hdr;
        pub fn thk_vcfw_write(w: *mut VcfW, rec: *mut Rec) -> c_int;

        pub fn thk_samr_open(path: *const c_char, reference: *const c_char) -> *mut SamR;
        pub fn thk_samr_close(r: *mut SamR);
        pub fn thk_samr_phasing_fields_only(r: *mut SamR, with_qual: c_int) -> c_int;
        pub fn thk_samr_load_index(r: *mut SamR, path: *const c_char) -> c_int;
        pub fn thk_samr_tid(r: *mut SamR, name: *const c_char) -> c_int;
        pub fn thk_samr_tid_len(r: *mut SamR, tid: c_int) -> i64;
        pub fn thk_samr_query(r: *mut SamR, tid: c_int, beg: i64, end: i64) -> c_int;
        pub fn thk_samr_next(r: *mut SamR, b: *mut Bam) -> c_int;

        pub fn thk_bam_new() -> *mut Bam;
        pub fn thk_bam_free(b: *mut Bam);
        pub fn thk_bam_get_view(b: *const Bam, v: *mut BamView);
        pub fn thk_bam_set_tag_uint(b: *mut Bam, tag: *const c_char, value: u32) -> c_int;

        pub fn thk_bgzf_open(path: *const c_char, mode: *const c_char) -> *mut Bgzf;
        pub fn thk_bgzf_close(f: *mut Bgzf) -> c_int;
        pub fn thk_bgzf_set_pool(f: *mut Bgzf, p: *mut Pool) -> c_int;
        pub fn thk_bgzf_write_hdr(f: *mut Bgzf, r: *const SamR) -> c_int;
        pub fn thk_bgzf_write_bam(f: *mut Bgzf, b: *const Bam) -> c_int;
        pub fn thk_bgzf_read_bam(f: *mut Bgzf, b: *mut Bam) -> c_int;

        pub fn thk_samw_open_cram(
            path: *const c_char,
            tmpl: *const SamR,
            reference: *const c_char,
            pool: *mut Pool,
        ) -> *mut SamW;
        pub fn thk_samw_close(w: *mut SamW) -> c_int;
        pub fn thk_samw_write(w: *mut SamW, b: *const Bam) -> c_int;
    }
}

fn cstr(s: &str) -> Result<CString> {
    CString::new(s).map_err(|_| anyhow!("string contains a NUL byte: {s:?}"))
}

fn cpath(p: &Path) -> Result<CString> {
    use std::os::unix::ffi::OsStrExt;
    CString::new(p.as_os_str().as_bytes())
        .map_err(|_| anyhow!("path contains a NUL byte: {}", p.display()))
}

/// htslib worker threads shared by the output files.
pub struct Pool(NonNull<ffi::Pool>);
// SAFETY: htslib thread pools are internally synchronised.
unsafe impl Send for Pool {}
unsafe impl Sync for Pool {}

impl Pool {
    pub fn new(threads: usize) -> Result<Pool> {
        // SAFETY: plain constructor; a null result is checked.
        NonNull::new(unsafe { ffi::thk_pool_new(threads as c_int) })
            .map(Pool)
            .context("cannot create htslib thread pool")
    }
}

impl Drop for Pool {
    fn drop(&mut self) {
        // SAFETY: owned pointer; all users are dropped before the pool.
        unsafe { ffi::thk_pool_free(self.0.as_ptr()) }
    }
}

/// An integer FORMAT value as seen on one sample.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TagInt {
    Absent,
    Missing,
    Value(i32),
}

/// One VCF/BCF record.
pub struct Record(NonNull<ffi::Rec>);
// SAFETY: a record is owned and used by one thread at a time.
unsafe impl Send for Record {}

impl Record {
    pub fn new() -> Result<Record> {
        // SAFETY: plain constructor; a null result is checked.
        NonNull::new(unsafe { ffi::thk_rec_new() })
            .map(Record)
            .context("out of memory allocating a VCF record")
    }

    /// 1-based position.
    pub fn pos(&self) -> i64 {
        // SAFETY: valid record pointer.
        unsafe { ffi::thk_rec_pos(self.0.as_ptr()) }
    }

    pub fn qual_is_zero(&self) -> bool {
        // SAFETY: valid record pointer.
        unsafe { ffi::thk_rec_qual_is_zero(self.0.as_ptr()) != 0 }
    }

    pub fn qual(&self) -> Option<f32> {
        let mut q = 0.0;
        // SAFETY: valid record and output pointer.
        (unsafe { ffi::thk_rec_qual(self.0.as_ptr(), &mut q) } != 0).then_some(q)
    }

    pub fn alleles(&self) -> Vec<Box<[u8]>> {
        // SAFETY: the record was unpacked by the reader, so allele pointers are
        // valid NUL-terminated strings for indices below n_allele.
        unsafe {
            (0..ffi::thk_rec_n_allele(self.0.as_ptr()))
                .map(|i| {
                    CStr::from_ptr(ffi::thk_rec_allele(self.0.as_ptr(), i))
                        .to_bytes()
                        .into()
                })
                .collect()
        }
    }

    pub fn n_sample(&self) -> usize {
        // SAFETY: valid record pointer.
        unsafe { ffi::thk_rec_n_sample(self.0.as_ptr()) as usize }
    }
}

impl Drop for Record {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_rec_free(self.0.as_ptr()) }
    }
}

/// VCF/BCF reader.
pub struct VcfReader(NonNull<ffi::VcfR>);
// SAFETY: a reader is owned and used by one thread at a time.
unsafe impl Send for VcfReader {}

impl VcfReader {
    pub fn open(path: &str) -> Result<VcfReader> {
        let c = cstr(path)?;
        // SAFETY: valid C string; a null result is checked.
        NonNull::new(unsafe { ffi::thk_vcfr_open(c.as_ptr()) })
            .map(VcfReader)
            .with_context(|| format!("cannot open VCF file {path}"))
    }

    pub fn load_index(&mut self, path: &str) -> Result<()> {
        let c = cstr(path)?;
        // SAFETY: valid reader and C string.
        if unsafe { ffi::thk_vcfr_load_index(self.0.as_ptr(), c.as_ptr()) } != 0 {
            bail!("fetch requires an index: cannot load an index for {path}");
        }
        Ok(())
    }

    fn hdr(&self) -> *mut ffi::Hdr {
        // SAFETY: valid reader.
        unsafe { ffi::thk_vcfr_hdr(self.0.as_ptr()) }
    }

    pub fn has_format(&self, tag: &str) -> Result<bool> {
        let c = cstr(tag)?;
        // SAFETY: valid header and C string.
        Ok(unsafe { ffi::thk_hdr_has_format(self.hdr(), c.as_ptr()) } != 0)
    }

    pub fn add_header_line(&mut self, line: &str) -> Result<()> {
        let c = cstr(line)?;
        // SAFETY: valid header and C string.
        if unsafe { ffi::thk_hdr_add_line(self.hdr(), c.as_ptr()) } != 0 {
            bail!("cannot add VCF header line {line}");
        }
        Ok(())
    }

    pub fn sample_index(&self, name: &str) -> Result<Option<usize>> {
        let c = cstr(name)?;
        // SAFETY: valid header and C string.
        let i = unsafe { ffi::thk_hdr_sample_index(self.hdr(), c.as_ptr()) };
        Ok(usize::try_from(i).ok())
    }

    /// Contig names in header order.
    pub fn contigs(&self) -> Vec<String> {
        // SAFETY: indices are within the header's contig dictionary.
        unsafe {
            (0..ffi::thk_hdr_ncontigs(self.hdr()))
                .map(|i| {
                    CStr::from_ptr(ffi::thk_hdr_contig_name(self.hdr(), i))
                        .to_string_lossy()
                        .into_owned()
                })
                .collect()
        }
    }

    pub fn contig_length(&self, name: &str) -> Result<i64> {
        let c = cstr(name)?;
        // SAFETY: valid header and C string.
        match unsafe { ffi::thk_hdr_contig_len(self.hdr(), c.as_ptr()) } {
            -1 => bail!("contig {name} is not declared in the VCF header"),
            0 => bail!("contig {name} has no length in the VCF header"),
            n => Ok(n),
        }
    }

    /// Start a half-open, 0-based overlap query.
    pub fn query(&mut self, contig: &str, start: i64, stop: i64) -> Result<()> {
        if start < 0 || stop < start {
            bail!("invalid coordinates: start ({start}) > stop ({stop}) or negative");
        }
        let c = cstr(contig)?;
        // SAFETY: valid reader and C string.
        match unsafe { ffi::thk_vcfr_query(self.0.as_ptr(), c.as_ptr(), start, stop) } {
            0 => Ok(()),
            -1 => bail!("invalid contig {contig}: not declared in the VCF header"),
            _ => bail!("fetch requires an index"),
        }
    }

    pub fn next_record(&mut self) -> Result<Option<Record>> {
        let rec = Record::new()?;
        // SAFETY: valid reader and record.
        match unsafe { ffi::thk_vcfr_next(self.0.as_ptr(), rec.0.as_ptr()) } {
            1 => Ok(Some(rec)),
            0 => Ok(None),
            e => bail!("error {e} while reading VCF records"),
        }
    }

    /// Raw htslib genotype values of one sample (empty if the record has no GT).
    pub fn genotype(&mut self, rec: &Record, sample: usize) -> Vec<i32> {
        let mut out: *const i32 = ptr::null();
        // SAFETY: valid reader and record; `out` points into the reader's
        // buffer and is copied before the buffer can change.
        unsafe {
            let n = ffi::thk_rec_gt(self.0.as_ptr(), rec.0.as_ptr(), sample as c_int, &mut out);
            if n <= 0 {
                Vec::new()
            } else {
                std::slice::from_raw_parts(out, n as usize).to_vec()
            }
        }
    }

    pub fn format_int(&mut self, rec: &Record, tag: &CStr, sample: usize) -> Result<TagInt> {
        let mut value = 0;
        // SAFETY: valid reader, record, C string and output pointer.
        let ret = unsafe {
            ffi::thk_rec_fmt_int(
                self.0.as_ptr(),
                rec.0.as_ptr(),
                tag.as_ptr(),
                sample as c_int,
                &mut value,
            )
        };
        match ret {
            0 => Ok(TagInt::Absent),
            1 => Ok(TagInt::Missing),
            2 => Ok(TagInt::Value(value)),
            _ => bail!("FORMAT/{} is not an integer field", tag.to_string_lossy()),
        }
    }

    /// Whether FILTER is exactly `PASS`.
    pub fn is_pass(&self, rec: &Record) -> bool {
        // SAFETY: valid reader and unpacked record.
        unsafe { ffi::thk_rec_is_pass(self.0.as_ptr(), rec.0.as_ptr()) != 0 }
    }

    /// An integer FORMAT value if there is a usable one.
    pub fn optional_format_int(&mut self, rec: &Record, tag: &CStr, sample: usize) -> Option<i32> {
        match self.format_int(rec, tag, sample) {
            Ok(TagInt::Value(v)) => Some(v),
            _ => None,
        }
    }

    pub fn sample_name(&self, i: usize) -> Option<String> {
        // SAFETY: valid header; the result is null or a NUL-terminated name.
        unsafe {
            let p = ffi::thk_hdr_sample_name(self.hdr(), i as c_int);
            (!p.is_null()).then(|| CStr::from_ptr(p).to_string_lossy().into_owned())
        }
    }

    /// The contig length from the header, if it declares one.
    pub fn declared_length(&self, name: &str) -> Option<i64> {
        let c = cstr(name).ok()?;
        // SAFETY: valid header and C string.
        let n = unsafe { ffi::thk_hdr_contig_len(self.hdr(), c.as_ptr()) };
        (n > 0).then_some(n)
    }

    /// Open a writer whose header is a copy of this reader's header.
    pub fn writer(&self, path: &str, mode: &str, pool: Option<&Pool>) -> Result<VcfWriter> {
        let (p, m) = (cstr(path)?, cstr(mode)?);
        let pool = pool.map_or(ptr::null_mut(), |p| p.0.as_ptr());
        // SAFETY: valid strings, header and (optional) pool.
        NonNull::new(unsafe { ffi::thk_vcfw_open(p.as_ptr(), m.as_ptr(), self.hdr(), pool) })
            .map(VcfWriter)
            .with_context(|| format!("cannot create VCF output {path}"))
    }
}

impl Drop for VcfReader {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_vcfr_close(self.0.as_ptr()) }
    }
}

/// VCF/BCF writer.
pub struct VcfWriter(NonNull<ffi::VcfW>);

/// Indexed FASTA.
pub struct Fasta(NonNull<ffi::Fai>);
// SAFETY: a handle is owned and used by one thread at a time.
unsafe impl Send for Fasta {}

impl Fasta {
    pub fn open(path: &str) -> Result<Fasta> {
        let c = cstr(path)?;
        // SAFETY: valid C string; a null result is checked.
        NonNull::new(unsafe { ffi::thk_fai_open(c.as_ptr()) })
            .map(Fasta)
            .with_context(|| format!("cannot open reference FASTA {path}"))
    }

    /// Bases of `[start, end)`, clipped to the end of the contig.
    pub fn fetch(&mut self, contig: &str, start: i64, end: i64) -> Result<Vec<u8>> {
        if end <= start {
            return Ok(Vec::new());
        }
        let c = cstr(contig)?;
        let mut len = 0;
        // SAFETY: valid handle, C string and output pointer; the returned
        // buffer holds `len` bytes and is released after copying.
        unsafe {
            let p = ffi::thk_fai_fetch(self.0.as_ptr(), c.as_ptr(), start, end - 1, &mut len);
            if p.is_null() {
                bail!("cannot read {contig}:{start}-{end} from the reference FASTA");
            }
            let out = std::slice::from_raw_parts(p.cast::<u8>(), len.max(0) as usize).to_vec();
            ffi::thk_free(p.cast());
            Ok(out)
        }
    }
}

impl Drop for Fasta {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_fai_close(self.0.as_ptr()) }
    }
}
// SAFETY: a writer is owned and used by one thread at a time.
unsafe impl Send for VcfWriter {}

impl VcfWriter {
    fn hdr(&self) -> *mut ffi::Hdr {
        // SAFETY: valid writer.
        unsafe { ffi::thk_vcfw_hdr(self.0.as_ptr()) }
    }

    pub fn set_genotype(&mut self, rec: &mut Record, sample: usize, vals: &[i32]) -> Result<()> {
        // SAFETY: valid header, record and slice.
        let ret = unsafe {
            ffi::thk_rec_set_gt(
                self.hdr(),
                rec.0.as_ptr(),
                sample as c_int,
                vals.as_ptr(),
                vals.len() as c_int,
            )
        };
        if ret != 0 {
            bail!("cannot update the genotype at position {}", rec.pos());
        }
        Ok(())
    }

    /// Set (or with `None` mark missing) an integer FORMAT value.
    pub fn set_format_int(
        &mut self,
        rec: &mut Record,
        tag: &CStr,
        sample: usize,
        value: Option<i32>,
    ) -> Result<()> {
        // SAFETY: valid header, record and C string.
        let ret = unsafe {
            ffi::thk_rec_set_fmt_int(
                self.hdr(),
                rec.0.as_ptr(),
                tag.as_ptr() as *const c_char,
                sample as c_int,
                c_int::from(value.is_none()),
                value.unwrap_or(0),
            )
        };
        if ret != 0 {
            bail!(
                "cannot update FORMAT/{} at position {}",
                tag.to_string_lossy(),
                rec.pos()
            );
        }
        Ok(())
    }

    /// Create a file with a new header of `lines` and a single sample.
    pub fn create(
        path: &str,
        mode: &str,
        lines: &[String],
        sample: &str,
        pool: Option<&Pool>,
    ) -> Result<VcfWriter> {
        let (p, m, s) = (cstr(path)?, cstr(mode)?, cstr(sample)?);
        let lines: Vec<CString> = lines.iter().map(|l| cstr(l)).collect::<Result<_>>()?;
        let pointers: Vec<*const c_char> = lines.iter().map(|l| l.as_ptr()).collect();
        let pool = pool.map_or(ptr::null_mut(), |p| p.0.as_ptr());
        // SAFETY: all strings and the pointer array outlive the call.
        NonNull::new(unsafe {
            ffi::thk_vcfw_open_new(
                p.as_ptr(),
                m.as_ptr(),
                pointers.as_ptr(),
                pointers.len() as c_int,
                s.as_ptr(),
                pool,
            )
        })
        .map(VcfWriter)
        .with_context(|| format!("cannot create VCF output {path}"))
    }

    /// Write a record given as a VCF text line.
    pub fn write_line(&mut self, line: &str) -> Result<()> {
        let c = cstr(line)?;
        // SAFETY: valid writer and C string.
        if unsafe { ffi::thk_vcfw_write_line(self.0.as_ptr(), c.as_ptr()) } != 0 {
            bail!("cannot write VCF record: {line}");
        }
        Ok(())
    }

    pub fn write(&mut self, rec: &mut Record) -> Result<()> {
        // SAFETY: valid writer and record.
        if unsafe { ffi::thk_vcfw_write(self.0.as_ptr(), rec.0.as_ptr()) } != 0 {
            bail!("cannot write VCF record at position {}", rec.pos());
        }
        Ok(())
    }

    pub fn close(self) -> Result<()> {
        let p = self.0.as_ptr();
        std::mem::forget(self);
        // SAFETY: ownership was released above, so this closes exactly once.
        if unsafe { ffi::thk_vcfw_close(p) } != 0 {
            bail!("error while closing the VCF output");
        }
        Ok(())
    }
}

impl Drop for VcfWriter {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_vcfw_close(self.0.as_ptr()) };
    }
}

/// One alignment record.
pub struct Bam(NonNull<ffi::Bam>);
// SAFETY: a record is owned and used by one thread at a time.
unsafe impl Send for Bam {}

/// Borrowed view of the fields phasing needs.
pub struct BamFields<'a> {
    pub pos: i64,
    /// `bam_endpos`: one past the last reference base.
    pub end: i64,
    pub qname: &'a [u8],
    pub cigar: &'a [u32],
    /// 4-bit packed sequence.
    pub seq: &'a [u8],
    /// Base qualities, `0xff` when absent.
    pub qual: &'a [u8],
    pub seq_len: usize,
    pub flag: u16,
    pub mapq: u8,
}

impl Bam {
    pub fn new() -> Result<Bam> {
        // SAFETY: plain constructor; a null result is checked.
        NonNull::new(unsafe { ffi::thk_bam_new() })
            .map(Bam)
            .context("out of memory allocating an alignment record")
    }

    pub fn fields(&self) -> BamFields<'_> {
        // SAFETY: the view's pointers refer to the record's own data, which
        // cannot change while `self` is borrowed.
        unsafe {
            let mut v = std::mem::zeroed::<ffi::BamView>();
            ffi::thk_bam_get_view(self.0.as_ptr(), &mut v);
            let seq_len = v.l_qseq.max(0) as usize;
            BamFields {
                pos: v.pos,
                end: v.endpos,
                qname: CStr::from_ptr(v.qname).to_bytes(),
                cigar: std::slice::from_raw_parts(v.cigar, v.n_cigar as usize),
                seq: std::slice::from_raw_parts(v.seq, seq_len.div_ceil(2)),
                qual: std::slice::from_raw_parts(v.qual, seq_len),
                seq_len,
                flag: v.flag,
                mapq: v.mapq,
            }
        }
    }

    /// Replace an integer tag the way pysam's `set_tag` does.
    pub fn set_tag(&mut self, tag: &CStr, value: u32) -> Result<()> {
        // SAFETY: valid record and two-character tag.
        if unsafe { ffi::thk_bam_set_tag_uint(self.0.as_ptr(), tag.as_ptr(), value) } != 0 {
            bail!("cannot set tag {} on a read", tag.to_string_lossy());
        }
        Ok(())
    }
}

impl Drop for Bam {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_bam_free(self.0.as_ptr()) }
    }
}

/// SAM/BAM/CRAM reader.
pub struct SamReader {
    ptr: NonNull<ffi::SamR>,
    path: String,
}
// SAFETY: a reader is owned and used by one thread at a time.
unsafe impl Send for SamReader {}

impl SamReader {
    pub fn open(path: &str, reference: Option<&str>) -> Result<SamReader> {
        let p = cstr(path)?;
        let r = reference.map(cstr).transpose()?;
        let rp = r.as_ref().map_or(ptr::null(), |r| r.as_ptr());
        // SAFETY: valid C strings (reference may be null).
        let ptr = NonNull::new(unsafe { ffi::thk_samr_open(p.as_ptr(), rp) })
            .with_context(|| format!("cannot open alignment file {path}"))?;
        Ok(SamReader {
            ptr,
            path: path.to_string(),
        })
    }

    /// Skip decoding CRAM fields that are not used; `with_qual` keeps the
    /// base qualities.
    pub fn phasing_fields_only(&mut self, with_qual: bool) -> Result<()> {
        let with_qual = c_int::from(with_qual);
        // SAFETY: valid reader.
        if unsafe { ffi::thk_samr_phasing_fields_only(self.ptr.as_ptr(), with_qual) } != 0 {
            bail!("cannot configure CRAM decoding for {}", self.path);
        }
        Ok(())
    }

    pub fn load_index(&mut self) -> Result<()> {
        let p = cstr(&self.path)?;
        // SAFETY: valid reader and C string.
        if unsafe { ffi::thk_samr_load_index(self.ptr.as_ptr(), p.as_ptr()) } != 0 {
            bail!("cannot load the index of {}", self.path);
        }
        Ok(())
    }

    pub fn contig_id(&self, name: &str) -> Result<i32> {
        let c = cstr(name)?;
        // SAFETY: valid reader and C string.
        match unsafe { ffi::thk_samr_tid(self.ptr.as_ptr(), c.as_ptr()) } {
            t if t >= 0 => Ok(t),
            _ => bail!(
                "invalid contig `{name}`: not in the header of {}",
                self.path
            ),
        }
    }

    pub fn contig_length(&self, tid: i32) -> i64 {
        // SAFETY: valid reader.
        unsafe { ffi::thk_samr_tid_len(self.ptr.as_ptr(), tid) }
    }

    pub fn query(&mut self, tid: i32, start: i64, end: i64) -> Result<()> {
        // SAFETY: valid reader with a loaded index.
        if unsafe { ffi::thk_samr_query(self.ptr.as_ptr(), tid, start, end) } != 0 {
            bail!("cannot query region in {}", self.path);
        }
        Ok(())
    }

    /// Read the next record into `rec`; `false` at the end of the data.
    pub fn read(&mut self, rec: &mut Bam) -> Result<bool> {
        // SAFETY: valid reader and record.
        match unsafe { ffi::thk_samr_next(self.ptr.as_ptr(), rec.0.as_ptr()) } {
            n if n >= 0 => Ok(true),
            -1 => Ok(false),
            e => bail!(
                "error {e} while reading {} (truncated or corrupt file, or missing CRAM \
                 reference: see --reference)",
                self.path
            ),
        }
    }

    /// Open a CRAM writer using this file's header.
    pub fn cram_writer(
        &self,
        path: &Path,
        reference: Option<&str>,
        pool: Option<&Pool>,
    ) -> Result<CramWriter> {
        let p = cpath(path)?;
        let r = reference.map(cstr).transpose()?;
        let rp = r.as_ref().map_or(ptr::null(), |r| r.as_ptr());
        let pool = pool.map_or(ptr::null_mut(), |p| p.0.as_ptr());
        // SAFETY: valid strings, template reader and (optional) pool.
        NonNull::new(unsafe { ffi::thk_samw_open_cram(p.as_ptr(), self.ptr.as_ptr(), rp, pool) })
            .map(CramWriter)
            .with_context(|| format!("cannot create CRAM output {}", path.display()))
    }
}

impl Drop for SamReader {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_samr_close(self.ptr.as_ptr()) }
    }
}

/// BGZF stream carrying BAM data.
pub struct BgzfWriter(NonNull<ffi::Bgzf>);
// SAFETY: a stream is owned and used by one thread at a time.
unsafe impl Send for BgzfWriter {}

impl BgzfWriter {
    /// `mode` is a bgzf mode such as `"w"` (default level) or `"w1"`.
    pub fn create(path: &Path, mode: &str) -> Result<BgzfWriter> {
        let (p, m) = (cpath(path)?, cstr(mode)?);
        // SAFETY: valid C strings; a null result is checked.
        NonNull::new(unsafe { ffi::thk_bgzf_open(p.as_ptr(), m.as_ptr()) })
            .map(BgzfWriter)
            .with_context(|| format!("cannot create {}", path.display()))
    }

    /// Compress on `pool` instead of the calling thread. The pool must outlive
    /// the stream.
    pub fn use_pool(&mut self, pool: &Pool) -> Result<()> {
        // SAFETY: valid stream and pool.
        if unsafe { ffi::thk_bgzf_set_pool(self.0.as_ptr(), pool.0.as_ptr()) } != 0 {
            bail!("cannot attach the thread pool to a BGZF stream");
        }
        Ok(())
    }

    pub fn write_header(&mut self, template: &SamReader) -> Result<()> {
        // SAFETY: valid stream and reader.
        if unsafe { ffi::thk_bgzf_write_hdr(self.0.as_ptr(), template.ptr.as_ptr()) } != 0 {
            bail!("cannot write a BAM header");
        }
        Ok(())
    }

    pub fn write(&mut self, rec: &Bam) -> Result<()> {
        // SAFETY: valid stream and record.
        if unsafe { ffi::thk_bgzf_write_bam(self.0.as_ptr(), rec.0.as_ptr()) } != 0 {
            bail!("cannot write a BAM record (disk full?)");
        }
        Ok(())
    }

    pub fn close(self) -> Result<()> {
        let p = self.0.as_ptr();
        std::mem::forget(self);
        // SAFETY: ownership was released above, so this closes exactly once.
        if unsafe { ffi::thk_bgzf_close(p) } != 0 {
            bail!("error while closing a BGZF stream (disk full?)");
        }
        Ok(())
    }
}

impl Drop for BgzfWriter {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_bgzf_close(self.0.as_ptr()) };
    }
}

/// Reader for header-less BAM data in a BGZF stream.
pub struct BamStream(NonNull<ffi::Bgzf>);

impl BamStream {
    pub fn open(path: &Path) -> Result<BamStream> {
        let p = cpath(path)?;
        // SAFETY: valid C strings; a null result is checked.
        NonNull::new(unsafe { ffi::thk_bgzf_open(p.as_ptr(), c"r".as_ptr()) })
            .map(BamStream)
            .with_context(|| format!("cannot open {}", path.display()))
    }

    /// Read the next record into `rec`; `false` at the end of the data.
    pub fn read(&mut self, rec: &mut Bam) -> Result<bool> {
        // SAFETY: valid stream and record.
        match unsafe { ffi::thk_bgzf_read_bam(self.0.as_ptr(), rec.0.as_ptr()) } {
            n if n >= 0 => Ok(true),
            -1 => Ok(false),
            e => bail!("error {e} while reading a temporary BAM stream"),
        }
    }
}

impl Drop for BamStream {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_bgzf_close(self.0.as_ptr()) };
    }
}

/// CRAM file writer.
pub struct CramWriter(NonNull<ffi::SamW>);
// SAFETY: a writer is owned and used by one thread at a time.
unsafe impl Send for CramWriter {}

impl CramWriter {
    pub fn write(&mut self, rec: &Bam) -> Result<()> {
        // SAFETY: valid writer and record.
        if unsafe { ffi::thk_samw_write(self.0.as_ptr(), rec.0.as_ptr()) } != 0 {
            bail!("cannot write a CRAM record");
        }
        Ok(())
    }

    pub fn close(self) -> Result<()> {
        let p = self.0.as_ptr();
        std::mem::forget(self);
        // SAFETY: ownership was released above, so this closes exactly once.
        if unsafe { ffi::thk_samw_close(p) } != 0 {
            bail!("error while closing a CRAM output");
        }
        Ok(())
    }
}

impl Drop for CramWriter {
    fn drop(&mut self) {
        // SAFETY: owned pointer.
        unsafe { ffi::thk_samw_close(self.0.as_ptr()) };
    }
}
