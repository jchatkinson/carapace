//! The progress record (`docs/results-store.md` § Progress): what a frontend shows while a run goes on. Native
//! `run --progress` prints one per line; the wasm session returns one from each store-mode `advance`. Counts marked
//! "since the last record" reset each time a record is taken.

use serde::Serialize;

use super::StoreStage;
use crate::input_v1::diagnostics::{InStepDetail, VerdictDetail};
use crate::input_v1::StepOutcome;

#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct IterationStats {
    /// Newton iterations of the last step.
    pub last: u32,
    /// Mean over the steps since the last record (0 when none).
    pub mean: f64,
    /// Most over the steps since the last record.
    pub max: u32,
}

#[derive(Debug, Clone, Default, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProgressRecord {
    /// The stage the last step belonged to (None before the first step).
    pub stage_index: Option<u32>,
    pub stage_id: Option<String>,
    pub kind: Option<String>,
    pub stage_count: u32,
    /// Steps taken in that stage so far, and how many it plans (0 when it doesn't say, e.g. a stage that stops on a criterion).
    pub stage_step: u32,
    pub steps_planned: u32,
    /// Load factor (static), time (transient) or mode (response spectrum) at the last step.
    pub pseudo_time: f64,
    /// Steps over the whole run.
    pub steps: u64,
    pub iterations: IterationStats,
    /// Since the last record.
    pub factorizations: u32,
    pub cutbacks: u32,
    /// Seconds since the run started, and the step rate since the last record.
    pub elapsed: f64,
    pub steps_per_second: f64,
    /// Every stage has run (or the run stopped).
    pub done: bool,
    /// The transient step under way, between the attempts of its recovery (`None` between steps).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub in_step: Option<InStepDetail>,
    /// Steps recovery took so far, over the run.
    pub recovered: u32,
    /// The last step with a failed attempt.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub last_failure: Option<LastFailure>,
    /// The costliest step so far (by its seconds).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub worst: Option<WorstStep>,
    /// The recovery piece size being carried, `dt / 2^pieceHalvings` (0: whole steps).
    pub piece_halvings: u32,
}

/// The last step that had a failed attempt.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct LastFailure {
    pub stage_id: Option<String>,
    pub stage_step: u32,
    pub time: f64,
    pub verdict: Option<VerdictDetail>,
    pub failed_attempts: u32,
    pub deepest_halving: u32,
}

/// The costliest step so far.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct WorstStep {
    pub stage_id: Option<String>,
    pub stage_step: u32,
    pub time: f64,
    pub seconds: f64,
}

/// Follows `advance` outcomes and makes progress records.
#[derive(Debug, Clone)]
pub struct ProgressTracker {
    stages: Vec<StoreStage>,
    record: ProgressRecord,
    iterations_sum: u64,
    iterations_count: u32,
    steps_at_record: u64,
    elapsed_at_record: f64,
}

impl ProgressTracker {
    pub fn new(stages: Vec<StoreStage>) -> Self {
        let stage_count = stages.len() as u32;
        ProgressTracker {
            stages,
            record: ProgressRecord {
                stage_count,
                ..ProgressRecord::default()
            },
            iterations_sum: 0,
            iterations_count: 0,
            steps_at_record: 0,
            elapsed_at_record: 0.0,
        }
    }

    /// Takes in one `advance` outcome. `stage_id` is the stage `advance` ran in: `Session::current_stage_id` read
    /// before the call (a call never runs past the end of a stage).
    pub fn observe(&mut self, outcome: &StepOutcome, stage_id: Option<&str>) {
        let r = &mut self.record;
        r.done = outcome.done;
        r.in_step = outcome.in_step.clone();
        if let Some(at) = &outcome.in_step {
            r.piece_halvings = at.halvings;
        }
        if outcome.steps_taken == 0 && outcome.in_step.is_none() {
            return;
        }
        if r.stage_id.as_deref() != stage_id {
            let stage = self.stages.iter().find(|s| Some(s.id.as_str()) == stage_id);
            r.stage_index = stage.map(|s| s.index);
            r.stage_id = stage_id.map(str::to_owned);
            r.kind = stage.map(|s| s.kind.clone());
            r.steps_planned = stage.map_or(0, |s| s.planned_steps);
            r.stage_step = 0;
        }
        let first_step = r.stage_step;
        r.stage_step += outcome.steps_taken;
        r.steps += u64::from(outcome.steps_taken);
        r.pseudo_time = outcome.load_factor;
        for (k, d) in outcome.step_diagnostics.iter().enumerate() {
            let stage_step = first_step + k as u32 + 1;
            if r.worst.as_ref().is_none_or(|w| d.seconds > w.seconds) && d.seconds > 0.0 {
                r.worst = Some(WorstStep {
                    stage_id: r.stage_id.clone(),
                    stage_step,
                    time: d.progress,
                    seconds: d.seconds,
                });
            }
            if let Some(rec) = d.recovery {
                r.recovered += 1;
                if rec.failed_attempts > 0 {
                    r.last_failure = Some(LastFailure {
                        stage_id: r.stage_id.clone(),
                        stage_step,
                        time: d.progress,
                        verdict: rec.verdict,
                        failed_attempts: rec.failed_attempts,
                        deepest_halving: rec.deepest_halving,
                    });
                }
            }
            if outcome.in_step.is_none() {
                r.piece_halvings = d.recovery.map_or(0, |rec| rec.end_halving);
            }
            r.iterations.last = d.iterations;
            r.iterations.max = r.iterations.max.max(d.iterations);
            self.iterations_sum += u64::from(d.iterations);
            self.iterations_count += 1;
            r.factorizations += d.factorizations;
            r.cutbacks += d.retries();
        }
    }

    /// The record now, `elapsed` seconds into the run; resets the counts since the last record.
    pub fn record(&mut self, elapsed: f64) -> ProgressRecord {
        let r = &mut self.record;
        r.elapsed = elapsed;
        let dt = elapsed - self.elapsed_at_record;
        r.steps_per_second = if dt > 0.0 {
            (r.steps - self.steps_at_record) as f64 / dt
        } else {
            0.0
        };
        r.iterations.mean = if self.iterations_count > 0 {
            self.iterations_sum as f64 / f64::from(self.iterations_count)
        } else {
            0.0
        };
        let out = r.clone();
        r.iterations.max = 0;
        r.iterations.mean = 0.0;
        r.factorizations = 0;
        r.cutbacks = 0;
        self.iterations_sum = 0;
        self.iterations_count = 0;
        self.steps_at_record = r.steps;
        self.elapsed_at_record = elapsed;
        out
    }
}
