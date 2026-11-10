use super::*;
use crate::sample::{SegmentInstance, UnitInstance};

/// Gene-minus pack in gene orientation: units CAG/CAA are emitted as CTG/TTG. Interval
/// `[10, 16)` holds (CTG)2 on the reference; a pathogenic class favours CAA.
fn pack(reverse: bool) -> Pack {
    let json = format!(
        r#"{{"schema":"tralala-locus-pack/1","id":"T_G","version":"0","licence":"MIT",
        "attribution":[],"identity":{{"gene":"G","strand":"-"}},
        "chrom_class":"autosome","count_convention":"x","unit_orientation":"gene",
        "builds":{{"b":{{"chrom":"c","start0":10,"end":16,"reference_allele":{{}},"reverse":{reverse}}}}},
        "units":{{"CAG":"CAG","CAA":"CAA"}},
        "segments":[
          {{"id":"r","kind":"repeat","length":{{"kind":"uniform","min":1,"max":9}},
            "chain":{{"start":{{"CAG":0.9,"CAA":0.1}},"transitions":{{"CAG":{{"CAG":0.5,"CAA":0.5}},"CAA":{{"CAG":1.0}}}}}}}},
          {{"id":"tail","kind":"fixed","sequence":"GG"}}],
        "allele_classes":[{{"id":"p","weight":0,"label":"pathogenic","segments":[
          {{"id":"r","kind":"repeat","length":{{"kind":"uniform","min":1,"max":9}},
            "chain":{{"start":{{"CAA":1.0}},"transitions":{{"CAA":{{"CAA":1.0}}}}}}}}]}}],
        "ranges":{{"counted_segments":["r"]}},
        "provenance":{{}}}}"#
    );
    serde_json::from_str(&json).expect("pack")
}

fn hap(copy: u32, fraction: f64, units: &[&str]) -> Haplotype {
    let unit = |s: &&str| UnitInstance {
        symbol: (*s).into(),
        sequence: (*s).into(),
        variant: None,
    };
    Haplotype {
        name: format!("T_G.c{copy}.1"),
        copy,
        fraction,
        class: "default".into(),
        segments: vec![
            SegmentInstance {
                id: "r".into(),
                repeat: true,
                units: units.iter().map(unit).collect(),
            },
            SegmentInstance {
                id: "tail".into(),
                repeat: false,
                units: vec![unit(&"GG")],
            },
        ],
    }
}

#[test]
fn motifs_are_oriented_primary_from_pathogenic_class() {
    assert_eq!(motifs(&pack(false), "b").expect("m"), ["TTG", "CTG"]);
    // A reversed build reads the gene strand: units stay as written.
    assert_eq!(motifs(&pack(true), "b").expect("m"), ["CAA", "CAG"]);
}

#[test]
fn vcf_record_and_catalogs() {
    let p = pack(false);
    let (h1, h2, h2b) = (
        hap(1, 1.0, &["CAG", "CAG"]),
        hap(2, 0.7, &["CAG", "CAA", "CAG"]),
        hap(2, 0.3, &["CAG"]),
    );
    // Alleles in reference orientation (the caller passes them already assembled).
    let haps = [
        (&h1, b"ctgCTG".as_slice()),
        (&h2, b"CTGTTGCTG".as_slice()),
        (&h2b, b"CTG".as_slice()),
    ];
    let l = LocusTruth {
        pack: &p,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"aCTGCTG",
        haps: &haps,
        snps: &[],
    };
    let vcf = truth_vcf(&[l], "S1", &[("tralala_build", "b")]).expect("vcf");
    let lines: Vec<&str> = vcf.lines().collect();
    assert_eq!(lines[1], "##tralala_build=b");
    assert_eq!(lines[2], "##contig=<ID=c,length=100>");
    assert!(lines[lines.len() - 2].ends_with("FORMAT\tS1"));
    // REF uppercased; h1 equals REF (index 0); the mosaic 0.3 component is left out.
    assert_eq!(
        *lines.last().expect("record"),
        "c\t10\tT_G\tACTGCTG\tACTGTTGCTG\t.\tPASS\tTRID=T_G;END=16;MOTIFS=TTG,CTG;STRUC=<TR>\tGT:AL:MC:REPCN\t0|1:6,9:0_2,1_2:2/3"
    );

    let cats = catalogs(&[l]).expect("catalogs");
    assert_eq!(
        cats["trgt.bed"],
        "c\t10\t16\tID=T_G;MOTIFS=TTG,CTG;STRUC=<TR>\n"
    );
    assert_eq!(cats["longtr.bed"], "c\t11\t16\tTTG,CTG\tT_G\n");
    assert_eq!(cats["straglr.bed"], "c\t10\t16\tTTG\tT_G\tT_G\n");
    assert_eq!(cats["strkit.bed"], "c\t10\t16\tID=T_G;MOTIF=TTG\n");
    let eh: serde_json::Value = serde_json::from_str(&cats["expansionhunter.json"]).expect("json");
    assert_eq!(
        eh,
        json!([{"LocusId":"T_G","LocusStructure":"(TTG)*","ReferenceRegion":"c:10-16","VariantType":"Repeat"}])
    );
}

#[test]
fn haploid_and_absent_copies() {
    let p = pack(false);
    let h = hap(1, 1.0, &["CAG"]);
    let haps = [(&h, b"CTG".as_slice())];
    let mut l = LocusTruth {
        pack: &p,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"ACTGCTG",
        haps: &haps,
        snps: &[],
    };
    let vcf = truth_vcf(&[l], "S", &[]).expect("vcf");
    assert!(vcf.lines().last().expect("rec").ends_with("\t1:3:0_1:1"));
    l.haps = &[];
    let vcf = truth_vcf(&[l], "S", &[]).expect("vcf");
    assert!(vcf.lines().last().expect("header").starts_with("#CHROM"));
    l.ref_padded = b"ACTG";
    l.haps = &haps;
    assert!(truth_vcf(&[l], "S", &[]).is_err());
}

#[test]
fn flank_snps_are_phased_snv_records() {
    use crate::snp::{Source, Target};
    let pk = pack(false);
    let (h1, h2) = (hap(1, 1.0, &["CAG", "CAG"]), hap(2, 1.0, &["CAG", "CAG"]));
    let haps = [(&h1, b"CTGCTG".as_slice()), (&h2, b"CTGCTG".as_slice())];
    let snp = |pos: u64, alt: u8| Snp {
        target: Target::Flank { ref_pos: pos },
        ref_base: b'A',
        alt,
        source: Source::Random,
    };
    let (g3, t3, c20) = (snp(3, b'G'), snp(3, b'T'), snp(20, b'C'));
    let unit = Snp {
        target: Target::Unit {
            segment: "r".into(),
            unit: 1,
            offset: 0,
        },
        ..snp(0, b'G')
    };
    let snps = [
        (h1.name.as_str(), &g3),
        (h2.name.as_str(), &t3),
        (h2.name.as_str(), &c20),
        (h1.name.as_str(), &unit),
    ];
    let l = LocusTruth {
        pack: &pk,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"ACTGCTG",
        haps: &haps,
        snps: &snps,
    };
    let vcf = truth_vcf(&[l], "S", &[]).expect("vcf");
    let recs: Vec<&str> = vcf.lines().filter(|r| !r.starts_with('#')).collect();
    // Sorted by POS around the repeat record at 10; the unit SNP makes no record of its own.
    assert_eq!(recs.len(), 3);
    assert_eq!(recs[0], "c\t3\t.\tA\tG,T\t.\tPASS\t.\tGT\t1|2");
    assert!(recs[1].starts_with("c\t10\tT_G\t"));
    assert_eq!(recs[2], "c\t20\t.\tA\tC\t.\tPASS\t.\tGT\t0|1");
}
