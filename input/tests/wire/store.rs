//! The results store: what a writer fed by a real multi-stage session writes is what its reader returns, by frame, by
//! column and by stage summary, at both precisions, with tiny chunks and tiles, with a recording interval and read while
//! the run is still going.

use carapace_input::input_v1::sequence::{BulkQuantity, BulkTable, RecorderSpec, StageSpec};
use carapace_input::input_v1::tables::ElementKind;
use carapace_input::input_v1::{decode, CarapaceInputV1};
use carapace_input::store::{
    self, MemorySink, Precision, StoreOptions, StoreReader, StoreWriter, STEP_RECORDED,
};

fn input() -> CarapaceInputV1 {
    let path = format!(
        "{}/tests/fixtures/bulk/frame3d.json",
        env!("CARGO_MANIFEST_DIR")
    );
    let mut input: CarapaceInputV1 =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let bulk = |table, quantity, element_kind| RecorderSpec::Bulk {
        table,
        quantity,
        element_kind,
        rows: None,
    };
    input.sequence.recorders = vec![
        RecorderSpec::NodeDisp { node: 1, dof: 0 },
        bulk(BulkTable::Nodes, BulkQuantity::Displacement, None),
        // Velocity scalars record only in transient stages: their column is NaN elsewhere.
        RecorderSpec::NodeVel { node: 2, dof: 1 },
        bulk(BulkTable::Nodes, BulkQuantity::Velocity, None),
        bulk(
            BulkTable::Elements,
            BulkQuantity::EndForce,
            Some(ElementKind::ElasticBeamColumn3d),
        ),
    ];
    input
}

/// The run's rows (every sample, every column) and each sample's stage, gathered directly from the outcomes.
struct Expected {
    rows: Vec<Vec<f64>>,
    stages: Vec<u32>,
    columns: usize,
}

fn expected() -> Expected {
    let mut session = decode(input()).unwrap();
    let channels = session.store_channels();
    let columns: usize = channels.iter().map(|c| c.width as usize).sum();
    let (mut rows, mut stages) = (Vec::new(), Vec::new());
    loop {
        let outcome = session.advance(7);
        assert!(outcome.error.is_none(), "{:?}", outcome.error);
        let s = &outcome.recorder_samples;
        let count = outcome.bulk_batches.first().map_or(0, |b| b.progress.len());
        for f in 0..count {
            let mut row = vec![f64::NAN; columns];
            for k in 0..s.len() {
                row[channels[s.recorder_index[k] as usize].column as usize] =
                    s.values[s.offsets[k] as usize + f];
            }
            for b in &outcome.bulk_batches {
                let ch = &channels[b.recorder_index];
                let w = ch.width as usize;
                row[ch.column as usize..ch.column as usize + w]
                    .copy_from_slice(&b.values[f * w..(f + 1) * w]);
            }
            rows.push(row);
            stages.push(outcome.bulk_batches[0].stage_index as u32);
        }
        if outcome.done {
            break;
        }
    }
    Expected {
        rows,
        stages,
        columns,
    }
}

/// Runs the session into a memory store, checkpointing after every call and reading back while running.
fn write(options: StoreOptions) -> MemorySink {
    let input = input();
    let header = input.header.clone();
    let stages = store::stages_of(&input);
    let mut session = decode(input).unwrap();
    let mut writer = StoreWriter::new(
        MemorySink::default(),
        &header,
        session.store_channels(),
        stages,
        options,
    )
    .unwrap();
    let mut seen = 0;
    loop {
        let outcome = session.advance(7);
        writer.push(&outcome, 0.0).unwrap();
        writer.checkpoint().unwrap();
        // A live reader sees a growing, consistent prefix.
        let live = StoreReader::open(writer.sink().clone()).unwrap();
        assert!(live.recorded_samples() >= seen);
        seen = live.recorded_samples();
        if seen > 0 {
            live.frame(seen - 1).unwrap();
        }
        if outcome.done {
            break;
        }
    }
    let modal = serde_json::to_vec(&session.modal_results()).unwrap();
    writer.set_modal(&modal).unwrap();
    writer.finish("complete", None).unwrap();
    writer.into_sink()
}

fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
}

fn small(precision: Precision, record_every: Vec<u32>, columns: usize) -> StoreOptions {
    // Tiles of 5 samples, chunks of 2: every boundary case on a short run.
    StoreOptions {
        precision,
        buffer_bytes: columns * 8 * 5,
        chunk_bytes: columns * precision.bytes() * 2,
        record_every,
        input_hash: "test".into(),
    }
}

#[test]
fn frames_columns_and_summaries_round_trip() {
    let e = expected();
    assert!(
        e.stages.iter().any(|s| *s != e.stages[0]),
        "the fixture has several recorded stages"
    );
    let sink = write(small(Precision::F64, Vec::new(), e.columns));
    let reader = StoreReader::open(sink).unwrap();
    assert_eq!(reader.manifest.status, "complete");
    assert!(reader.manifest.modal);
    assert_eq!(reader.recorded_samples() as usize, e.rows.len());
    for (r, row) in e.rows.iter().enumerate() {
        let frame = reader.frame(r as u32).unwrap();
        assert!(
            frame.iter().zip(row).all(|(a, b)| same(*a, *b)),
            "frame {r}"
        );
    }
    let columns: Vec<usize> = (0..e.columns).step_by(5).chain([e.columns - 1]).collect();
    for (k, values) in reader.columns(&columns).unwrap().iter().enumerate() {
        for (r, v) in values.iter().enumerate() {
            assert!(
                same(*v, e.rows[r][columns[k]]),
                "column {} sample {r}",
                columns[k]
            );
        }
    }
    let steps = reader.steps().unwrap();
    assert_eq!(steps.len(), e.rows.len());
    assert!(steps
        .iter()
        .enumerate()
        .all(|(i, s)| s.recorded == i as i32 && s.flags & STEP_RECORDED != 0));
    // Summaries: brute force over each stage's rows.
    let summaries = reader.summaries().unwrap();
    for summary in &summaries {
        assert!(summary.complete);
        let rows: Vec<&Vec<f64>> = e
            .rows
            .iter()
            .zip(&e.stages)
            .filter(|(_, s)| **s == summary.stage)
            .map(|(r, _)| r)
            .collect();
        assert_eq!(summary.samples as usize, rows.len());
        for c in 0..e.columns {
            let values: Vec<f64> = rows.iter().map(|r| r[c]).collect();
            assert!(
                same(summary.initial[c], values[0])
                    && same(summary.last[c], *values.last().unwrap())
            );
            let min = values
                .iter()
                .copied()
                .filter(|v| !v.is_nan())
                .fold(f64::INFINITY, f64::min);
            let max = values
                .iter()
                .copied()
                .filter(|v| !v.is_nan())
                .fold(f64::NEG_INFINITY, f64::max);
            if min.is_finite() {
                assert_eq!(summary.min[c], min, "stage {} column {c}", summary.stage);
                assert_eq!(summary.max[c], max);
                let at = summary.argmax[c] as usize;
                assert_eq!(e.rows[at][c], max);
            } else {
                assert!(summary.min[c].is_nan() && summary.argmin[c].is_nan());
            }
        }
    }
    let recorded: std::collections::BTreeSet<u32> = e.stages.iter().copied().collect();
    assert_eq!(summaries.len(), recorded.len());
}

#[test]
fn single_precision_frames_are_the_values_rounded() {
    let e = expected();
    let reader = StoreReader::open(write(small(Precision::F32, Vec::new(), e.columns))).unwrap();
    for (r, row) in e.rows.iter().enumerate() {
        let frame = reader.frame(r as u32).unwrap();
        assert!(
            frame
                .iter()
                .zip(row)
                .all(|(a, b)| same(*a, f64::from(*b as f32))),
            "frame {r}"
        );
    }
    // Summaries stay f64.
    let summary = &reader.summaries().unwrap()[0];
    let rows: Vec<&Vec<f64>> = e
        .rows
        .iter()
        .zip(&e.stages)
        .filter(|(_, s)| **s == summary.stage)
        .map(|(r, _)| r)
        .collect();
    assert!(same(summary.last[0], rows.last().unwrap()[0]));
}

#[test]
fn a_recording_interval_keeps_every_nth_sample_and_each_stages_last() {
    let e = expected();
    let input = input();
    let every: Vec<u32> = input.sequence.stages.iter().map(|_| 3).collect();
    assert!(input
        .sequence
        .stages
        .iter()
        .any(|s| matches!(s, StageSpec::Transient { .. })));
    let reader = StoreReader::open(write(small(Precision::F64, every, e.columns))).unwrap();
    let mut kept = Vec::new();
    let mut k = 0;
    for (i, stage) in e.stages.iter().enumerate() {
        if i > 0 && e.stages[i - 1] != *stage {
            k = 0;
        }
        let last = i + 1 == e.stages.len() || e.stages[i + 1] != *stage;
        if k % 3 == 0 || last {
            kept.push(i);
        }
        k += 1;
    }
    assert_eq!(reader.recorded_samples() as usize, kept.len());
    for (r, &i) in kept.iter().enumerate() {
        let frame = reader.frame(r as u32).unwrap();
        assert!(
            frame.iter().zip(&e.rows[i]).all(|(a, b)| same(*a, *b)),
            "recorded {r} = sample {i}"
        );
    }
    let steps = reader.steps().unwrap();
    assert_eq!(steps.len(), e.rows.len());
    let recorded: Vec<usize> = steps
        .iter()
        .enumerate()
        .filter(|(_, s)| s.recorded >= 0)
        .map(|(i, _)| i)
        .collect();
    assert_eq!(recorded, kept);
    // Summaries still see every sample.
    let full = StoreReader::open(write(small(Precision::F64, Vec::new(), e.columns))).unwrap();
    let (a, b) = (reader.summaries().unwrap(), full.summaries().unwrap());
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!(
            (x.stage, x.samples, x.first_sample),
            (y.stage, y.samples, y.first_sample)
        );
        for (p, q) in [
            (&x.initial, &y.initial),
            (&x.last, &y.last),
            (&x.min, &y.min),
            (&x.max, &y.max),
            (&x.argmin, &y.argmin),
            (&x.argmax, &y.argmax),
        ] {
            assert!(p.iter().zip(q).all(|(u, v)| same(*u, *v)));
        }
    }
}

#[test]
fn a_directory_store_reads_back_and_detects_corruption() {
    let e = expected();
    let dir = std::env::temp_dir().join(format!("carapace-store-test-{}", std::process::id()));
    let input = input();
    let header = input.header.clone();
    let stages = store::stages_of(&input);
    let mut session = decode(input).unwrap();
    let sink = store::DirSink::create(&dir).unwrap();
    let mut writer = StoreWriter::new(
        sink,
        &header,
        session.store_channels(),
        stages,
        StoreOptions::default(),
    )
    .unwrap();
    loop {
        let outcome = session.advance(50);
        writer.push(&outcome, 0.0).unwrap();
        if outcome.done {
            break;
        }
    }
    writer.finish("complete", None).unwrap();
    let reader = StoreReader::open_dir(&dir).unwrap();
    assert_eq!(reader.recorded_samples() as usize, e.rows.len());
    let last = reader.frame(e.rows.len() as u32 - 1).unwrap();
    assert!(last
        .iter()
        .zip(e.rows.last().unwrap())
        .all(|(a, b)| same(*a, f64::from(*b as f32))));
    // Flip a byte of the first chunk.
    let path = dir.join("frames.dat");
    let mut bytes = std::fs::read(&path).unwrap();
    bytes[3] ^= 0xFF;
    std::fs::write(&path, bytes).unwrap();
    assert!(reader.frame(0).unwrap_err().contains("checksum"));
    std::fs::remove_dir_all(&dir).unwrap();
}
