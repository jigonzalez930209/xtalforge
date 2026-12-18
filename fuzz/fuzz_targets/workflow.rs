//! YAML and JSON workflow parser.
#![no_main]

use libfuzzer_sys::fuzz_target;
use xtalforge_agent::workflow::{Workflow, parse_yaml_value};

fuzz_target!(|data: &[u8]| {
    if let Ok(text) = std::str::from_utf8(data) {
        let _ = Workflow::from_text(text);
        let _ = Workflow::from_yaml(text);
        let _ = Workflow::from_json(text);
        let _ = parse_yaml_value(text);
    }
});
