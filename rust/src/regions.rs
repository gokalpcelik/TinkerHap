//! Which genomic regions to phase.

use anyhow::{anyhow, bail, Context, Result};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Region {
    pub contig: String,
    pub start: Option<i64>,
    pub end: Option<i64>,
    pub name: String,
}

impl Region {
    pub fn whole_contig(contig: String) -> Region {
        Region {
            contig,
            start: None,
            end: None,
            name: "<all>".into(),
        }
    }
}

fn parse_coordinate(s: &str) -> Result<i64> {
    s.replace('_', "")
        .parse()
        .map_err(|_| anyhow!("invalid coordinate '{s}'"))
}

/// Parse `RNAME[:STARTPOS][-ENDPOS]` with the original's prefix-match rules.
pub fn parse_region(text: &str) -> Result<Region> {
    let name_end = text.find(':').unwrap_or(text.len());
    if name_end == 0 {
        bail!("Invalid region format ({text})");
    }
    // Leading digits of `s`, and what follows them.
    fn digits(s: &str) -> (Option<&str>, &str) {
        let n = s.bytes().take_while(u8::is_ascii_digit).count();
        if n == 0 {
            (None, s)
        } else {
            (Some(&s[..n]), &s[n..])
        }
    }

    let mut rest = &text[name_end..];
    let mut start = None;
    if let Some(after) = rest.strip_prefix(':') {
        if let (Some(d), tail) = digits(after) {
            start = Some(parse_coordinate(d)?);
            rest = tail;
        }
    }
    let mut end = None;
    if let Some(after) = rest.strip_prefix('-') {
        if let (Some(d), _) = digits(after) {
            end = Some(parse_coordinate(d)?);
        }
    }
    Ok(Region {
        contig: text[..name_end].to_string(),
        start,
        end,
        name: text.to_string(),
    })
}

/// Read `chrom start end name` lines.
pub fn parse_bed(path: &str) -> Result<Vec<Region>> {
    let text = std::fs::read_to_string(path).with_context(|| format!("cannot read BED {path}"))?;
    let mut out = Vec::new();
    for (number, line) in text.lines().enumerate() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split_whitespace().collect();
        let [contig, start, end, name, ..] = fields[..] else {
            bail!("{path}:{}: expected at least 4 columns", number + 1);
        };
        out.push(Region {
            contig: contig.to_string(),
            start: Some(parse_coordinate(start).with_context(|| format!("{path}:{}", number + 1))?),
            end: Some(parse_coordinate(end).with_context(|| format!("{path}:{}", number + 1))?),
            name: name.to_string(),
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn region_forms() {
        let p = |t: &str| {
            let r = parse_region(t).unwrap();
            (r.contig, r.start, r.end)
        };
        assert_eq!(p("chr1"), ("chr1".into(), None, None));
        assert_eq!(p("chr1:5-9"), ("chr1".into(), Some(5), Some(9)));
        assert_eq!(p("chr1:5"), ("chr1".into(), Some(5), None));
        // The end is only read directly after the name or the start.
        assert_eq!(p("chr1:-9"), ("chr1".into(), None, None));
        assert_eq!(p("chr1-9"), ("chr1-9".into(), None, None));
        assert_eq!(p("chr1:x-9"), ("chr1".into(), None, None));
        assert!(parse_region(":5").is_err());
    }
}
