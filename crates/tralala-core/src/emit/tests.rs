use super::*;
use crate::pack::Patch;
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

        methylation: None,
        somatic: None,
        flank_deletion: None,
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
        flanks: [&[], &[]],
        haps: &haps,
        snps: &[],
    };
    let vcf = truth_vcf(&[l], "S1", &[("tralala_build", "b")]).expect("vcf");
    let lines: Vec<&str> = vcf.lines().collect();
    assert_eq!(lines[1], "##tralala_build=b");
    assert_eq!(lines[2], "##contig=<ID=c,length=100>");
    assert!(lines[lines.len() - 2].ends_with("FORMAT\tS1"));
    // REF uppercased; h1 equals REF (index 0); the mosaic 0.3 component is not in GT but in
    // MOSAIC_REPCN / MOSAIC_FRAC (0.3 of copy 2 = 0.15 of the sample).
    assert!(vcf.contains("##INFO=<ID=MOSAIC_REPCN,") && vcf.contains("##INFO=<ID=MOSAIC_FRAC,"));
    assert_eq!(
        *lines.last().expect("record"),
        "c\t10\tT_G\tACTGCTG\tACTGTTGCTG\t.\tPASS\tTRID=T_G;END=16;MOTIFS=TTG,CTG;STRUC=<TR>;MOSAIC_REPCN=1;MOSAIC_FRAC=0.15\tGT:AL:MC:REPCN\t0|1:6,9:0_2,1_2:2/3"
    );

    let cats = catalogs(&[l]).expect("catalogs");
    assert_eq!(
        cats["trgt.bed"],
        "c\t10\t16\tID=T_G;MOTIFS=TTG,CTG;STRUC=(TTG)n(CTG)n\n"
    );
    assert_eq!(cats["longtr.bed"], "c\t11\t16\tTTG,CTG\tT_G\n");
    assert_eq!(cats["straglr.bed"], "c\t10\t16\tTTG\tT_G\tT_G\n");
    // strkit starts at the padding base (9), so a left-aligned insertion stays inside.
    assert_eq!(cats["strkit.bed"], "c\t9\t16\tID=T_G;MOTIF=TTG\n");
    let eh: serde_json::Value = serde_json::from_str(&cats["expansionhunter.json"]).expect("json");
    assert_eq!(
        eh,
        json!([{"LocusId":"T_G","LocusStructure":"(TTG)*","ReferenceRegion":"c:10-16","VariantType":"Repeat"}])
    );
    assert_eq!(cats["skipped.tsv"], "id\treason\n");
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
        flanks: [&[], &[]],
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
        flanks: [&[], &[]],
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

#[test]
fn padding_base_snp_is_in_the_repeat_record() {
    use crate::snp::{Source, Target};
    // Issue #76: a SNP on the padding base (1-based POS 10 = start0) of copy 1 only.
    let pk = pack(false);
    let (h1, h2) = (hap(1, 1.0, &["CAG", "CAG"]), hap(2, 1.0, &["CAG"]));
    let haps = [(&h1, b"CTGCTG".as_slice()), (&h2, b"CTG".as_slice())];
    let snp = Snp {
        target: Target::Flank { ref_pos: 10 },
        ref_base: b'A',
        alt: b'G',
        source: Source::Random,
    };
    let snps = [(h1.name.as_str(), &snp)];
    let l = LocusTruth {
        pack: &pk,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"ACTGCTG",
        flanks: [&[], &[]],
        haps: &haps,
        snps: &snps,
    };
    let vcf = truth_vcf(&[l], "S", &[]).expect("vcf");
    let recs: Vec<&str> = vcf.lines().filter(|r| !r.starts_with('#')).collect();
    assert_eq!(recs.len(), 1, "{recs:?}");
    let f: Vec<&str> = recs[0].split('\t').collect();
    assert_eq!(&f[1..5], ["10", "T_G", "ACTGCTG", "GCTGCTG,ACTG"]);
    assert!(f[9].starts_with("1|2:6,3:"), "{}", f[9]);
    // Applying each GT allele at POS gives that copy's padding base plus its allele.
    let alleles: Vec<&str> = [f[3]].into_iter().chain(f[4].split(',')).collect();
    let gt: Vec<usize> = f[9][..3].split('|').map(|g| g.parse().unwrap()).collect();
    assert_eq!([alleles[gt[0]], alleles[gt[1]]], ["GCTGCTG", "ACTG"]);
}

#[test]
fn somatic_copy_reports_median_and_meth_field() {
    let p = pack(false);
    let so = crate::config::Somatic {
        segment: "r".into(),
        sd: 1.0,
        components: 3,
        shift: 0.0,
        skew: 0.0,
        interruption_attenuation: 0.0,
    };
    let mut h1 = hap(1, 1.0, &["CAG"]);
    h1.methylation = Some(0.9);
    let mut c2: Vec<Haplotype> = [3, 1, 2].map(|n| hap(2, 1.0 / 3.0, &vec!["CAG"; n])).into();
    for h in &mut c2 {
        h.somatic = Some(so.clone());
    }
    let alleles = ["CTGCTGCTG", "CTG", "CTGCTG"];
    let mut haps = vec![(&h1, b"CTG".as_slice())];
    haps.extend(c2.iter().zip(alleles).map(|(h, a)| (h, a.as_bytes())));
    let l = LocusTruth {
        pack: &p,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"ACTGCTG",
        flanks: [&[], &[]],
        haps: &haps,
        snps: &[],
    };
    let vcf = truth_vcf(&[l], "S", &[]).expect("vcf");
    assert!(vcf.contains("##FORMAT=<ID=METH,"));
    assert!(
        !vcf.contains("MOSAIC"),
        "somatic draws are not mosaic components"
    );
    // Copy 2: the median-length draw (2 units), not the first (3 units).
    assert!(
        vcf.lines()
            .last()
            .expect("rec")
            .ends_with("\tGT:AL:MC:REPCN:METH\t1|0:3,6:0_1,0_2:1/2:0.9,."),
        "{vcf}"
    );
    let plain = hap(1, 1.0, &["CAG"]);
    let haps = [(&plain, b"CTG".as_slice())];
    let vcf = truth_vcf(&[LocusTruth { haps: &haps, ..l }], "S", &[]).expect("vcf");
    assert!(!vcf.contains("METH"), "no METH without methylation");
}

/// The EH entry of one locus whose padded reference is `body` after a padding `A`.
fn eh_entry(p: &Pack, build: &str, body: &str) -> serde_json::Value {
    let eh = &cats_of(p, build, body)["expansionhunter.json"];
    serde_json::from_str::<serde_json::Value>(eh).expect("json")[0].clone()
}

/// The catalogues of one locus whose padded reference is `body` after a padding `A`.
fn cats_of(p: &Pack, build: &str, body: &str) -> BTreeMap<&'static str, String> {
    let padded = format!("A{body}");
    let l = LocusTruth {
        pack: p,
        build,
        chrom: "chr",
        chrom_len: 1 << 30,
        ref_padded: padded.as_bytes(),
        flanks: [&[], &[]],
        haps: &[],
        snps: &[],
    };
    catalogs(&[l]).expect("catalogs")
}

#[test]
fn eh_regions_per_segment() {
    let htt: Pack =
        serde_json::from_str(include_str!("../../../../packs/HD_HTT/pack.json")).expect("pack");
    let ref38 = format!("{}CAACAGCCGCCA{}", "CAG".repeat(19), "CCG".repeat(7));
    assert_eq!(
        eh_entry(&htt, "hg38", &ref38),
        json!({"LocusId":"HD_HTT","LocusStructure":"(CAG)*CAACAGCCGCCA(CCG)*",
            "ReferenceRegion":["chr:3074876-3074933","chr:3074945-3074966"],
            "VariantId":["HD_HTT_cag","HD_HTT_ccg"],"VariantType":["Repeat","Repeat"]})
    );
    // TRGT gets the same structure in v0.5.0 syntax (also accepted by current TRGT).
    assert_eq!(
        cats_of(&htt, "hg38", &ref38)["trgt.bed"],
        "chr\t3074876\t3074966\tID=HD_HTT;MOTIFS=CAG,CCG;STRUC=(CAG)nCAACAGCCGCCA(CCG)n\n"
    );
    // A reversed build reads the other strand: segments flip, motifs and literals revcomp.
    let mut rev = htt.clone();
    rev.builds.get_mut("hg38").expect("b").reverse = true;
    let rc = format!("{}TGGCGGCTGTTG{}", "CGG".repeat(7), "CTG".repeat(19));
    let e = eh_entry(&rev, "hg38", &rc);
    assert_eq!(e["LocusStructure"], "(CGG)*TGGCGGCTGTTG(CTG)*");
    assert_eq!(e["VariantId"], json!(["HD_HTT_ccg", "HD_HTT_cag"]));
    // A reference that does not tile (a CCA in the CCG run) keeps the single entry.
    let off = format!("{}CAACAGCCGCCA{}CCA", "CAG".repeat(19), "CCG".repeat(6));
    let single = json!({"LocusId":"HD_HTT","LocusStructure":"(CAG)*",
        "ReferenceRegion":"chr:3074876-3074966","VariantType":"Repeat"});
    assert_eq!(eh_entry(&htt, "hg38", &off), single);
    // An empty placeholder segment (motif-replacement loci) keeps the single entry.
    let mut empty = htt.clone();
    if let Segment::Fixed { sequence, .. } = &mut empty.segments[1] {
        sequence.clear();
    }
    assert_eq!(eh_entry(&empty, "hg38", &ref38), single);
    // Leading and trailing literals are left to EH's flanks.
    let tbp: Pack =
        serde_json::from_str(include_str!("../../../../packs/SCA17_TBP/pack.json")).expect("pack");
    let body = format!(
        "CAGCAGCAGCAACAACAA{}CAACAGCAA{}CAACAG",
        "CAG".repeat(8),
        "CAG".repeat(19)
    );
    let e = eh_entry(&tbp, "hg38", &body);
    assert_eq!(e["LocusStructure"], "(CAG)*CAACAGCAA(CAG)*");
    assert_eq!(
        e["ReferenceRegion"],
        json!(["chr:170561925-170561949", "chr:170561958-170562015"])
    );
    // A run with the `mid_lost` class (it empties the `mid` literal) gets the single interval (#81).
    let mut lost = hap(1, 1.0, &["CAG"]);
    lost.class = "mid_lost".into();
    let padded = format!("A{body}");
    let run = LocusTruth {
        pack: &tbp,
        build: "hg38",
        chrom: "chr",
        chrom_len: 1 << 30,
        ref_padded: padded.as_bytes(),
        flanks: [&[], &[]],
        haps: &[(&lost, b"CAG".as_slice())],
        snps: &[],
    };
    let eh = &catalogs(&[run]).expect("catalogs")["expansionhunter.json"];
    let e = serde_json::from_str::<serde_json::Value>(eh).expect("json")[0].clone();
    assert_eq!(e["LocusStructure"], "(CAG)*");
    assert!(e["ReferenceRegion"].is_string());
}

#[test]
fn eh_regions_skip_an_empty_class_segment() {
    // OPDM_TBC1D7's pure_ccg class empties the uncounted prefix repeat: zero copies, which `(X)*`
    // already allows, so the per-segment tiling stays (#185).
    let tbc: Pack = serde_json::from_str(include_str!("../../../../packs/OPDM_TBC1D7/pack.json"))
        .expect("pack");
    assert!(tbc.allele_classes.iter().any(|c| c.id == "pure_ccg"));
    let body = format!("{}{}", "CCGCTG".repeat(3), "CCG".repeat(4));
    let e = eh_entry(&tbc, "hg38", &body);
    // The prefix chain (CCGCTG, CCGCCG = a CCG pair, #189) would be CCGCYG, which also matches two
    // body CCGs; the clash keeps the prefix's top start unit, so the body boundary stays fixed.
    assert_eq!(e["LocusStructure"], "(CCGCTG)*(CCG)*");
    assert_eq!(
        e["ReferenceRegion"],
        json!(["chr:13328503-13328521", "chr:13328521-13328533"])
    );
    assert!(cats_of(&tbc, "hg38", &body)["trgt.bed"].contains("STRUC=(CCGCTG)n(CCG)n"));
    // A run with a pure_ccg haplotype keeps it too (unlike mid_lost, no literal is lost).
    let mut pure = hap(1, 1.0, &["CCG"]);
    pure.class = "pure_ccg".into();
    let padded = format!("A{body}");
    let run = LocusTruth {
        pack: &tbc,
        build: "hg38",
        chrom: "chr",
        chrom_len: 1 << 30,
        ref_padded: padded.as_bytes(),
        flanks: [&[], &[]],
        haps: &[(&pure, b"CCG".as_slice())],
        snps: &[],
    };
    let eh = &catalogs(&[run]).expect("catalogs")["expansionhunter.json"];
    let e = serde_json::from_str::<serde_json::Value>(eh).expect("json")[0].clone();
    assert_eq!(e["LocusStructure"], "(CCGCTG)*(CCG)*");
}

#[test]
fn eh_regions_multi_state_chains() {
    // hg38 reference bodies (UCSC hg38, pack intervals). Multi-unit chains get IUPAC motifs.
    let pack = |s: &str| -> Pack { serde_json::from_str(s).expect("pack") };
    let runx2 = pack(include_str!("../../../../packs/CCD_RUNX2/pack.json"));
    let body = "CAACAGCAGCAGCAACAGCAGCAGCAGCAACAGCAGCAGCAGCAGCAGCAACAGCAGCAGCAGCAGCAG\
                GAGGCGGCGGCGGCGGCTGCGGCGGCGGCGGCGGCTGCGGCGGCGGCAGCTGCA";
    assert_eq!(
        eh_entry(&runx2, "hg38", body),
        json!({"LocusId":"CCD_RUNX2","LocusStructure":"(CAR)*GAG(GCD)*",
            "ReferenceRegion":["chr:45422678-45422747","chr:45422750-45422801"],
            "VariantId":["CCD_RUNX2_polyQ","CCD_RUNX2_polyA"],"VariantType":["Repeat","Repeat"]})
    );
    // TRGT: IUPAC motifs as in TRGT's own catalogue (RUNX2 `(GCN)n`), MOTIFS lists every STRUC
    // motif with the primary (GCG, the counted polyA) one first.
    assert_eq!(
        cats_of(&runx2, "hg38", body)["trgt.bed"],
        "chr\t45422678\t45422801\tID=CCD_RUNX2;MOTIFS=GCD,CAR;STRUC=(CAR)nGAG(GCD)n\n"
    );
    // Two tracts with the 84 bp reference gap as a literal between them.
    let arx = pack(include_str!(
        "../../../../packs-region/REGION_ARX/pack.json"
    ));
    let gap =
        "CCCTGCGCCGTCCGGCCGTTCCCCGGGCCGCGCGGTTGGCGGTGGCGGCGGAGGGGCCTCCCCGCGTGGACCCGCCGTGGCCGT";
    let body = format!(
        "GGCCGCGGCGGCCGCGGCCGCGGCTGCCGCGGCGGC{gap}GGCGGCCGCTGCCGCCGCCGCCGCCGCCGCCGCCGCCGCCGCTGCCGC"
    );
    assert_eq!(
        eh_entry(&arx, "hg38", &body),
        json!({"LocusId":"REGION_ARX","LocusStructure":format!("(BGC)*{gap}(BGC)*"),
            "ReferenceRegion":["chr:25013529-25013565","chr:25013649-25013697"],
            "VariantId":["REGION_ARX_prts","REGION_ARX_eiee1"],"VariantType":["Repeat","Repeat"]})
    );
    // CAGV would also match the next tract's CAGA: cctg keeps its top start unit, and its greedy
    // run into the CAGA tract is cut back to its last end-state unit (CAGG).
    let dm2 = pack(include_str!("../../../../packs/DM2_CNBP/pack.json"));
    let body = format!(
        "{}CAGACAGGCAGACAGGCAGC{}{}{}",
        "CAGG".repeat(7),
        "CAGG".repeat(8),
        "CAGA".repeat(10),
        "CA".repeat(18)
    );
    assert_eq!(
        eh_entry(&dm2, "hg38", &body),
        json!({"LocusId":"DM2_CNBP","LocusStructure":"(CAGG)*(CAGA)*(CA)*",
            "ReferenceRegion":["chr:129172576-129172656","chr:129172656-129172696",
                "chr:129172696-129172732"],
            "VariantId":["DM2_CNBP_cctg","DM2_CNBP_tctg","DM2_CNBP_tg"],
            "VariantType":["Repeat","Repeat","Repeat"]})
    );
    // A reference that does not tile keeps the single (primary)* entry.
    assert!(eh_entry(&dm2, "hg38", &"A".repeat(156))["VariantId"].is_null());
    let units = ["GCG", "GCA", "GCT", "GCC"].map(|u| u.as_bytes().to_vec());
    assert_eq!(degenerate(&units), Some(b"GCN".to_vec()));
}

#[test]
fn primary_motif_comes_from_counted_segments() {
    // The uncounted polyQ comes first; the counted polyA must still give the motif.
    let p: Pack =
        serde_json::from_str(include_str!("../../../../packs/CCD_RUNX2/pack.json")).expect("pack");
    assert_eq!(motifs(&p, "hg38").expect("m")[0], "GCG");
}

#[test]
fn patched_build_is_skipped_in_catalogs() {
    // A patched build: no catalogue entries, the locus is listed as skipped; truth.vcf keeps it.
    let mut p = pack(false);
    p.builds.get_mut("b").expect("b").patches.push(Patch {
        start0: 11,
        end: 12,
        sequence: "T".into(),
        reason: "r".into(),
    });
    let h = hap(1, 1.0, &["CAG", "CAG"]);
    let haps = [(&h, b"CTGCTG".as_slice())];
    let l = LocusTruth {
        pack: &p,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"aCTGCTG",
        flanks: [&[], &[]],
        haps: &haps,
        snps: &[],
    };
    let cats = catalogs(&[l]).expect("catalogs");
    assert_eq!(cats["skipped.tsv"], "id\treason\nT_G\tpatched_build\n");
    assert_eq!(cats["trgt.bed"], "");
    assert_eq!(cats["expansionhunter.json"], "[]\n");
    assert!(
        truth_vcf(&[l], "S1", &[])
            .expect("vcf")
            .contains("TRID=T_G")
    );
}

#[test]
fn mc_counts_interruptions_under_the_nearest_motif() {
    // TRGT convention: a short fixed segment between codon repeats is cut into motif-length pieces,
    // each counted under its nearest motif; a piece that matches no motif exactly goes to the
    // closest one. The pack is reverse-oriented: CAG/CAA are CTG/TTG on the reference.
    let p = pack(false);
    let mut h = hap(1, 1.0, &["CAG", "CAG"]);
    h.segments[1].units[0].sequence = "CAGCAT".into(); // ref ATGCTG: ATG ~ TTG (1 mismatch), CTG
    let haps = [(&h, b"ATGCTGCTGCTG".as_slice())];
    let l = LocusTruth {
        pack: &p,
        build: "b",
        chrom: "c",
        chrom_len: 100,
        ref_padded: b"aCTGCTG",
        flanks: [&[], &[]],
        haps: &haps,
        snps: &[],
    };
    let motifs = vec!["TTG".to_string(), "CTG".to_string()];
    assert_eq!(motif_counts(&l, &motifs, &h).expect("mc"), "1_3");
    let plain = hap(1, 1.0, &["CAG", "CAG"]); // fixed "GG": not a whole number of motifs, uncounted
    assert_eq!(motif_counts(&l, &motifs, &plain).expect("mc"), "0_2");
}

#[test]
fn eh_regions_tiles_flipped_pack_with_end_states() {
    // Gene-orientation repeat on minus strand: A -> A | B, end_states = [B].
    // Reference body is rc(B) rc(A) rc(A) = TTG CTG CTG (length 9, ends in rc(start) = CTG).
    let json = r#"{"schema":"tralala-locus-pack/1","id":"T_FLIP","version":"1.0.0","licence":"MIT",
        "attribution":["a"],"identity":{"gene":"G","strand":"-"},
        "chrom_class":"autosome","count_convention":"x","unit_orientation":"gene",
        "builds":{"b":{"chrom":"c","start0":10,"end":19,"reference_allele":{}}},
        "units":{"A":"CAG","B":"CAA"},
        "segments":[{"id":"r","kind":"repeat","length":{"kind":"uniform","min":2,"max":9},
            "chain":{"start":{"A":1.0},"transitions":{"A":{"A":0.5,"B":0.5},"B":{"B":1.0}},
                     "end_states":["B"]}}],
        "provenance":{}}"#;
    let p: Pack = serde_json::from_str(json).expect("pack");
    let e = eh_entry(&p, "b", "TTGCTGCTG");
    assert_eq!(e["LocusStructure"], "(YTG)*");
    assert_eq!(e["ReferenceRegion"], json!(["chr:10-19"]));
    assert_eq!(e["VariantId"], json!(["T_FLIP_r"]));
}
