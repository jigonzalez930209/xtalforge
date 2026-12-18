//! Runtime deprecation warnings on the WASM surface (Task 23.4.2).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen::JsCast;
use wasm_bindgen::prelude::*;
use wasm_bindgen_test::*;
use xtalforge_wasm::{supercell_info, supercell_text};

const NACL_CIF: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");

#[wasm_bindgen_test]
fn supercell_info_warns_once_and_the_replacement_does_not() {
    let console = js_sys::Reflect::get(&js_sys::global(), &JsValue::from_str("console"))
        .expect("console must exist");
    let original = js_sys::Reflect::get(&console, &JsValue::from_str("warn"))
        .expect("console.warn must exist")
        .dyn_into::<js_sys::Function>()
        .expect("console.warn must be a function");
    let messages = js_sys::Array::new();
    let captured = messages.clone();
    let closure = Closure::wrap(Box::new(move |message: JsValue| {
        captured.push(&message);
    }) as Box<dyn FnMut(JsValue)>);
    js_sys::Reflect::set(
        &console,
        &JsValue::from_str("warn"),
        closure.as_ref().unchecked_ref(),
    )
    .expect("console.warn must be replaceable");

    let first = supercell_info(NACL_CIF, 2, 1, 1).expect("first supercell");
    let second = supercell_info(NACL_CIF, 2, 1, 1).expect("second supercell");
    let text = supercell_text(NACL_CIF, 2, 1, 1).expect("supercell text");

    js_sys::Reflect::set(&console, &JsValue::from_str("warn"), &original)
        .expect("console.warn must be restorable");
    drop(closure);

    assert!(!first.is_undefined());
    assert!(!second.is_undefined());
    assert!(!text.is_empty());
    assert_eq!(messages.length(), 1, "one warning per page and name");
    let message = messages.get(0).as_string().expect("warning is a string");
    assert!(message.contains("warning[deprecated_supercell_info]"));
    assert!(message.contains("Structure.supercell"));
}
