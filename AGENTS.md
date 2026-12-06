# Rust slice access

In performance-sensitive Rust code, prefer `get_unchecked` when existing invariants prove the bounds. State that proof in the adjacent `// SAFETY:` comment.
