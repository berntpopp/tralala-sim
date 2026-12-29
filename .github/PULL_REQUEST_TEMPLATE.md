<!-- Title: `type(scope): what changes (#N)`, plus ` (OUTPUT-CHANGING)` when simulated outputs can change. -->

## Summary
<!-- One or two sentences: what changes and why. Link an issue with "Closes #N" when one exists. -->

## Verification
<!-- What was run and what it showed. For an output change: which adapters or packs moved and how it was validated. For a change that should not alter output: show it is byte-identical. -->
<!-- Never paste patient data. Synthetic or aggregate figures only. -->

## Upgrade impact
<!-- "None", or the changed config key, default, or output field and what a user must do. -->

- [ ] `./scripts/check.sh full` passes with zero warnings.
- [ ] `python3 -W error -I -m unittest discover -s tools` passes cleanly.
- [ ] Tests cover the change, written before the fix, or no code changed.
- [ ] Output: the change is marked `(OUTPUT-CHANGING)` and validated, or the output is byte-identical.
- [ ] Any new crate dependency has an ADR in `docs/adr/`.
- [ ] `CHANGELOG.md` has a line under Unreleased, or the change is not user-visible.
- [ ] The affected docs in `docs/` and `README.md` are updated, or no doc is affected.
