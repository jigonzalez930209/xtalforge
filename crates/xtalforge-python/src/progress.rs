//! Python progress callbacks, `tqdm` bars and `KeyboardInterrupt` cancellation.
//!
//! Long-running operations accept a `progress=` keyword. It may be a callable
//! receiving an event dictionary (`stage`, `done`, `value` and, for force-field
//! runs, the `ProgressEvent` fields), a `tqdm` bar or any object with an
//! `update(n)` method, or `True` to create a `tqdm` bar when `tqdm` is
//! installed. Errors raised by the callback (including `KeyboardInterrupt`
//! from Python's signal handler) cancel the Rust run and are re-raised after
//! it stops.

use std::sync::{Arc, Mutex};

use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict};

use xtalforge::analysis::{
    Cancellation, Progress as AnalysisProgress, RunControl as AnalysisControl,
};
use xtalforge::ff::{CancelToken, ProgressEvent};

/// How progress notifications reach Python.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mode {
    Callback,
    Update,
}

#[derive(Debug, Default)]
struct Track {
    stage: String,
    done: usize,
}

/// Shared bridge from Rust run controls to one Python progress target.
pub(crate) struct ProgressSink {
    target: Option<Py<PyAny>>,
    mode: Mode,
    auto_tqdm: bool,
    track: Mutex<Track>,
    error: Mutex<Option<PyErr>>,
}

/// Builds a progress sink for an optional Python `progress` argument.
///
/// `None` and `False` still keep signal checking and cancellation active, but
/// do not send events to Python.
pub(crate) fn progress_sink(
    py: Python<'_>,
    progress: Option<Py<PyAny>>,
    description: &str,
) -> PyResult<Arc<ProgressSink>> {
    let mut target = progress;
    let mut auto_tqdm = false;
    let mut mode = Mode::Callback;
    if let Some(object) = &target {
        let bound = object.bind(py);
        if bound.is_instance_of::<PyBool>() {
            if !bound.extract::<bool>()? {
                target = None;
            } else {
                let kwargs = PyDict::new(py);
                kwargs.set_item("desc", description)?;
                kwargs.set_item("unit", "step")?;
                let bar = py
                    .import("tqdm")?
                    .getattr("tqdm")?
                    .call((), Some(&kwargs))?;
                target = Some(bar.unbind());
                auto_tqdm = true;
                mode = Mode::Update;
            }
        } else if bound.hasattr("update")? && bound.getattr("update")?.is_callable() {
            mode = Mode::Update;
        } else if !bound.is_callable() {
            return Err(crate::invalid_input(
                "progress must be callable, have an update method (for example a tqdm bar), or be True",
            ));
        }
    }
    Ok(Arc::new(ProgressSink {
        target,
        mode,
        auto_tqdm,
        track: Mutex::new(Track::default()),
        error: Mutex::new(None),
    }))
}

impl ProgressSink {
    fn delta(&self, stage: &str, done: usize) -> f64 {
        let mut track = self
            .track
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let delta = if track.stage == stage && done > track.done {
            done - track.done
        } else {
            1
        };
        track.stage.clear();
        track.stage.push_str(stage);
        track.done = done;
        delta as f64
    }

    fn record(&self, error: PyErr) {
        let mut slot = self
            .error
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if slot.is_none() {
            *slot = Some(error);
        }
    }

    fn emit_payload(
        &self,
        stage: &str,
        done: usize,
        cancel: &dyn Fn(),
        build: impl FnOnce(Python<'_>, &Bound<'_, PyDict>) -> PyResult<()>,
    ) {
        let result = Python::attach(|py| -> PyResult<()> {
            py.check_signals()?;
            if let Some(target) = &self.target {
                match self.mode {
                    Mode::Update => {
                        let delta = self.delta(stage, done);
                        target.bind(py).call_method1("update", (delta,))?;
                    }
                    Mode::Callback => {
                        let event = PyDict::new(py);
                        event.set_item("stage", stage)?;
                        event.set_item("done", done)?;
                        build(py, &event)?;
                        target.bind(py).call1((event,))?;
                    }
                }
            }
            py.check_signals()?;
            Ok(())
        });
        if let Err(error) = result {
            cancel();
            self.record(error);
        }
    }

    /// Reports one analysis event.
    pub(crate) fn emit_analysis(&self, event: &AnalysisProgress, cancel: &Cancellation) {
        self.emit_payload(
            &event.stage,
            event.done,
            &|| cancel.cancel(),
            |_py, dict| dict.set_item("value", event.value),
        );
    }

    /// Reports one force-field event.
    pub(crate) fn emit_ff(&self, event: &ProgressEvent, token: &CancelToken) {
        let (stage, done) = match event {
            ProgressEvent::Optimizer { step, .. } => ("optimizer", *step),
            ProgressEvent::Scan { point, .. } => ("scan", *point + 1),
            ProgressEvent::Dynamics { step, .. } => ("dynamics", *step),
        };
        self.emit_payload(stage, done, &|| token.cancel(), |_py, dict| {
            match event {
                ProgressEvent::Optimizer {
                    step,
                    energy,
                    max_force,
                } => {
                    dict.set_item("kind", "optimizer")?;
                    dict.set_item("step", *step)?;
                    dict.set_item("value", *energy)?;
                    dict.set_item("energy", *energy)?;
                    dict.set_item("max_force", *max_force)?;
                }
                ProgressEvent::Scan {
                    point,
                    target,
                    achieved,
                    energy,
                } => {
                    dict.set_item("kind", "scan")?;
                    dict.set_item("point", *point)?;
                    dict.set_item("value", *energy)?;
                    dict.set_item("target", *target)?;
                    dict.set_item("achieved", *achieved)?;
                    dict.set_item("energy", *energy)?;
                }
                ProgressEvent::Dynamics {
                    step,
                    potential,
                    kinetic,
                    temperature,
                } => {
                    dict.set_item("kind", "dynamics")?;
                    dict.set_item("step", *step)?;
                    dict.set_item("value", *potential)?;
                    dict.set_item("potential", *potential)?;
                    dict.set_item("kinetic", *kinetic)?;
                    dict.set_item("temperature", *temperature)?;
                }
            }
            Ok(())
        });
    }

    /// Closes an automatically created `tqdm` bar and re-raises the first error.
    pub(crate) fn finish(&self, py: Python<'_>) -> PyResult<()> {
        if self.auto_tqdm
            && let Some(target) = &self.target
        {
            let _ = target.bind(py).call_method0("close");
        }
        let error = self
            .error
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take();
        if let Some(error) = error {
            return Err(error);
        }
        py.check_signals()
    }
}

/// Finishes a progress sink and re-raises its first Python error.
pub(crate) fn take_error(sink: &Arc<ProgressSink>, py: Python<'_>) -> PyResult<()> {
    sink.finish(py)
}

/// Builds an analysis run control that reports to `sink` and cancels on error.
pub(crate) fn analysis_control(sink: &Arc<ProgressSink>) -> AnalysisControl {
    let cancellation = Cancellation::new();
    let callback_cancellation = cancellation.clone();
    let callback_sink = sink.clone();
    AnalysisControl::new()
        .with_cancellation(cancellation)
        .with_progress(move |event| callback_sink.emit_analysis(event, &callback_cancellation))
}
