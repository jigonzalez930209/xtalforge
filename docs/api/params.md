# Typed parameters

`ParamSpec` describes a value a module, engine or builder needs before it
runs: name, `ParamType`, default, help text, required flag and optional group.
`ParamSet` owns the descriptions and the current values.

```rust
use xtalforge::core::{ParamSet, ParamSpec, ParamType};
use serde_json::json;

let set = ParamSet::new().with_param(ParamSpec {
    name: "symprec".to_owned(),
    kind: ParamType::Float { min: Some(0.0), max: Some(1.0), unit: Some("Angstrom".to_owned()) },
    default: json!(0.001),
    help: "Position tolerance".to_owned(),
    required: false,
    group: Some("Symmetry".to_owned()),
})?;
```

`ParamType` is `Integer`, `Float`, `Boolean`, `Choice`, `Text`, `Vector3` or
`Path`. `validate` checks one value, `set` validates before storing,
`check_required` reports missing required parameters and `schema` returns a
JSON Schema draft 2020-12 object with the defaults and help text. Integer and
float bounds use `minimum`/`maximum`; a `Choice` is a string with `enum`; a
`Vector3` is a three-number array. The Python test validates every preset
schema with `jsonschema`.

`PRESET_NAMES` lists the built-in sets and `presets()` returns each name with
its `ParamSet`; `preset(name)` returns one. `ParamSet::to_json`/`from_json`
persist and revalidate a parameter set.

The CLI, Python and WASM flag generation from the same description is Task
3.8.2; the schema is already the input for that generation.
