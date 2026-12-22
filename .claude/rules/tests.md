---
paths:
  - "**/tests/**"
---

# Tests

- Integration tests are one binary per area: `<crate>/tests/<area>/main.rs` plus a module per feature. Add a test to the module for its
  feature, with the 2D and 3D cases in the same module. Shared wire builders are in `input/tests/wire/common.rs`.
- A test that takes more than a few seconds in a debug build is `#[ignore = "slow …"]`, so plain `cargo test` stays fast; CI runs everything
  with `--include-ignored`.
- The docs site publishes a test report (`docs-site/gen_tests.py`) built from `cargo test` output, each test's `///` doc comment and its file's
  `//!` header. Say there what the test checks, its reference and its tolerance.
