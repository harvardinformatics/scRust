//! S0's collation (docs/PLAN.md G5, G7; milestone M42): R's levels(factor(<gene names>)) under the
//! workflow's LC_COLLATE (en_US.UTF-8, through ICU 78.3's root collator), from validation/R/s0_vectors.R:
//! tier T's committed sample (tests/fixtures/nmath/s0_collation_tenx_test.txt) and every run's features in
//! data/soupx/s0/collation/ (the 62 runs of tiers T, P and the panel; skipped where absent, required with
//! SCRUST_S0_RUNS=all). The levels are distinct, so R's order of them does not depend on the order they
//! came in: the test scrambles them and orders them again.

use rcollate::Collator;

fn read_lines(path: &std::path::Path) -> Vec<String> {
    let bytes = scio::tenx::read_maybe_gz(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    String::from_utf8(bytes).unwrap().lines().map(str::to_string).collect()
}

/// A fixed scramble: reversed, then every 7th taken in turn (a permutation for any length).
fn scramble(v: &[String]) -> Vec<String> {
    let mut r: Vec<String> = v.iter().rev().cloned().collect();
    let n = r.len();
    let mut out = Vec::with_capacity(n);
    for start in 0..7.min(n) {
        let mut i = start;
        while i < n {
            out.push(std::mem::take(&mut r[i]));
            i += 7;
        }
    }
    out
}

fn check(coll: &Collator, levels: &[String], what: &str) {
    let got = coll.factor_levels(&scramble(levels));
    assert_eq!(got.len(), levels.len(), "{what}: length");
    if let Some(i) = got.iter().zip(levels).position(|(a, b)| a != b) {
        panic!("{what}: level {i}: got {:?}, R has {:?}", got[i], levels[i]);
    }
}

#[test]
fn levels_of_tier_t_features() {
    let coll = Collator::for_locale("en_US.UTF-8").unwrap();
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/nmath/s0_collation_tenx_test.txt");
    let levels = read_lines(&p);
    assert!(levels.len() > 1000);
    check(&coll, &levels, "tenx_test");
}

#[test]
fn levels_of_every_runs_features() {
    let all = std::env::var("SCRUST_S0_RUNS").map(|v| v == "all").unwrap_or(false);
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../data/soupx/s0/collation");
    let Ok(rd) = std::fs::read_dir(&dir) else {
        assert!(!all, "{}: missing", dir.display());
        eprintln!("{}: absent; skipped", dir.display());
        return;
    };
    let coll = Collator::for_locale("en_US.UTF-8").unwrap();
    let mut files: Vec<_> = rd.filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.to_string_lossy().ends_with(".txt.gz")).collect();
    files.sort();
    let (mut runs, mut names) = (0, 0);
    for p in &files {
        let levels = read_lines(p);
        check(&coll, &levels, &p.file_name().unwrap().to_string_lossy());
        runs += 1;
        names += levels.len();
    }
    eprintln!("collation: {runs} runs, {names} names, all in R's order");
    assert!(!all || runs == 62, "{runs} runs, want 62");
}
