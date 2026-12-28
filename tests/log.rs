use pihunt::log::{Kind, Params, Record, read, spawn_writer};

fn record(id: &str) -> Record {
    Record {
        job_id: id.into(),
        batch: "t".into(),
        pihunt_version: "0.1.0".into(),
        started: "2026-09-22T00:00:00Z".into(),
        elapsed_ms: 5,
        params: Params {
            base: 10,
            period: 2,
            degrees: [1, 1],
            extras: vec!["log2".into()],
            coeff_bound: 1000,
            precision_digits: 80,
            gamma: 1.16,
            max_iterations: 10,
            finder: "classic".into(),
            algo_version: 1,
        },
        columns: vec!["pi".into()],
        dropped: vec![],
        outcome: Kind::Excluded,
        bound: Some("1.000e4".into()),
        closeness: Some(2.5),
        iterations: 3,
        relation: None,
        verify: None,
        tag: None,
        note: None,
        escalated_from: None,
    }
}

#[test]
fn writes_appends_and_reads_back() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("sub/out.jsonl");
    for ids in [["a", "b"], ["c", "d"]] {
        let (tx, h) = spawn_writer(&path).unwrap();
        for id in ids {
            tx.send(record(id)).unwrap();
        }
        drop(tx);
        h.join().unwrap().unwrap();
    }
    let back = read(&path).unwrap();
    assert_eq!(
        back.iter().map(|r| r.job_id.as_str()).collect::<Vec<_>>(),
        ["a", "b", "c", "d"]
    );
    assert_eq!(back[0], record("a"));
    let line = std::fs::read_to_string(&path).unwrap();
    assert!(line.contains("\"outcome\":\"excluded\""));
}

#[test]
fn reads_stage1_records_without_escalated_from() {
    let mut v = serde_json::to_value(record("old")).unwrap();
    v.as_object_mut().unwrap().remove("escalated_from");
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("old.jsonl");
    std::fs::write(&path, format!("{v}\n")).unwrap();
    assert_eq!(read(&path).unwrap(), vec![record("old")]);
}

fn append(path: &std::path::Path, id: &str) {
    let (tx, h) = spawn_writer(path).unwrap();
    tx.send(record(id)).unwrap();
    drop(tx);
    h.join().unwrap().unwrap();
}

fn ids(path: &std::path::Path) -> Vec<String> {
    read(path).unwrap().into_iter().map(|r| r.job_id).collect()
}

/// A run killed mid-write leaves a partial or unterminated last line. The log must stay readable,
/// and the next run must not glue its first record onto that line.
#[test]
fn survives_a_write_cut_short_by_a_crash() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("out.jsonl");
    let torn = serde_json::to_string(&record("torn")).unwrap();
    for cut in 1..torn.len() {
        std::fs::remove_file(&path).ok();
        append(&path, "a");
        let mut data = std::fs::read(&path).unwrap();
        data.extend_from_slice(&torn.as_bytes()[..cut]);
        std::fs::write(&path, data).unwrap();
        assert_eq!(ids(&path), ["a"], "cut at {cut}");
        append(&path, "b");
        assert_eq!(ids(&path), ["a", "b"], "cut at {cut}");
    }

    // Complete record, only the newline missing: it counts, and is kept.
    std::fs::write(&path, &torn).unwrap();
    append(&path, "b");
    assert_eq!(ids(&path), ["torn", "b"]);
}

#[test]
fn corruption_before_the_last_line_is_still_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("out.jsonl");
    append(&path, "a");
    let good = std::fs::read_to_string(&path).unwrap();
    std::fs::write(&path, format!("{{\"job_id\":\n{good}")).unwrap();
    assert!(read(&path).unwrap_err().contains("out.jsonl:1:"));
}
