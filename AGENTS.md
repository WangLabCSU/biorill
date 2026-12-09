# Record APIs

- Keep reading and writing records fast. Expose plain text fields as bytes and offer checked UTF-8 access. Parse complex fields on demand.
- Support editing and validating individual fields from borrowed or owned input. A replacement may change length. Reuse untouched storage where possible and let downstream code use the edited value directly, without writing and rereading it.
- Support creating records directly from field values. Accept typed values for complex fields so callers can construct them without encoding them as text first.

# On-demand validation

Across biorill, check only what the requested operation needs to locate records, access data safely, and uphold the guarantees of its return type. Defer other field and cross-field checks to explicit validation or typed parsing operations.

# Rust slice access

In performance-sensitive Rust code, prefer `get_unchecked` when existing invariants prove the bounds. State that proof in the adjacent `// SAFETY:` comment.

# Rust visibility

Prefer private fields and methods. Use `pub(super)` sparingly. Choose public APIs according to how callers use each type.
