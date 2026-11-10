# Phase 4 agent brief (shared rules)

Read first: `.planning/design/architecture.md`, `locus-pack-schema.md`, `config-schema.md`,
`ponytail-ledger.md`, `roadmap.md`, and the contract in `crates/tralala-core/src/*.rs`.

## Rules
1. **Ponytail.** Invoke the `ponytail:ponytail` skill before you write code.
   - Write the least code that fully solves your task.
   - Prefer std. Every deliberate shortcut gets a `// ponytail: <limit>; upgrade: <path>` comment.
   - Never cut validation, error handling, determinism or tests.
2. **Contract.** Keep the public signatures in `crates/tralala-core/src/*.rs` as they are. If one is truly wrong, change it minimally and list the change in your final message.
   - Private helpers and fields are yours.
   - Do not touch files outside your ownership list.
3. **No new dependencies.** The workspace deps are fixed (serde, serde_json, toml, thiserror, sha2, rand_chacha, lexopt). Dev-dependencies need a one-line justification in your final message.
4. **Core is pure.** `tralala-core` does no fs, process, env or clock access and starts no threads. No locus names appear in core code (`MUC1`, `HTT`, ... only in tests or fixtures).
5. **Determinism.** All randomness comes from `rng::Stream`. Iterate `BTreeMap`, never `HashMap`, where order reaches output.
6. **Lints.** Run `cargo fmt --all` and `cargo clippy --workspace --all-targets -- -D warnings`. Files you do not own will still contain `todo!()`, so ignore `clippy::todo` / `unimplemented` hits in those files only. Your own files must be clean. Over-budget items need `#[expect(clippy::<lint>, reason = "...")]` at the item.
7. **Tests.** Test every non-trivial function with unit tests in the same file (`#[cfg(test)]`). Parity tests and fixtures go where your brief says. Golden files are blessed with `TRALALA_BLESS=1`.
8. **Synthetic data only.** Public reference sequence snippets are fine; never real individuals or patients.
9. **Finish.** Commit on your branch with a conventional-commit message ending in
   `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
   Final message, at most 25 lines:
   - what you built;
   - test results, quoted from actual output;
   - any contract changes;
   - every unresolved item that needs a GitHub issue, each as `ISSUE: <title> — <one line>`.
