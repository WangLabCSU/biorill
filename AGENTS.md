# On-demand validation

Across biorill, check only what the requested operation needs to locate records, access data safely, and uphold the guarantees of its return type. Defer other field and cross-field checks to explicit validation or typed parsing operations.

# Rust slice access

In performance-sensitive Rust code, prefer `get_unchecked` when existing invariants prove the bounds. State that proof in the adjacent `// SAFETY:` comment.
