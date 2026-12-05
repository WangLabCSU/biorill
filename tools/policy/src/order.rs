use std::collections::{HashMap, HashSet};

use syn::visit::{self, Visit};
use syn::{Block, Expr, ExprCall, ExprMethodCall, ImplItem, Item, PatIdent, Signature, Visibility};

use super::Checker;

impl Checker<'_> {
    pub(super) fn free_helpers(&mut self, items: &[Item]) {
        let functions = items.iter().filter_map(|item| match item {
            Item::Fn(f) => Some((&f.sig, &*f.block, &f.vis)),
            _ => None,
        });
        self.direct_calls(functions, false);
    }

    pub(super) fn inherent_helpers(&mut self, methods: &[ImplItem]) {
        let functions = methods.iter().filter_map(|item| match item {
            ImplItem::Fn(f) => Some((&f.sig, &f.block, &f.vis)),
            _ => None,
        });
        self.direct_calls(functions, true);
    }

    fn direct_calls<'a>(
        &mut self,
        functions: impl Iterator<Item = (&'a Signature, &'a Block, &'a Visibility)>,
        methods: bool,
    ) {
        let functions: Vec<_> = functions.collect();
        let mut names = HashSet::new();
        let mut duplicates = HashSet::new();
        for (sig, ..) in &functions {
            let name = sig.ident.to_string();
            if !names.insert(name.clone()) {
                duplicates.insert(name);
            }
        }

        // Only order leaf helpers. Recursive groups and calls resolved in other
        // impls, macro expansions, or scopes cannot be ordered from this syntax.
        let mut earlier_leaves = HashMap::new();
        for (sig, block, vis) in functions {
            let mut calls = Calls {
                methods,
                ..Calls::default()
            };
            calls.visit_signature(sig);
            calls.visit_block(block);
            let mut leaf = true;
            for callee in calls.found.difference(&calls.shadowed) {
                leaf &= !names.contains(callee);
                if let Some(line) = earlier_leaves.get(callee) {
                    self.error(
                        *line,
                        &format!("place private helper {callee} after caller {}", sig.ident),
                    );
                }
            }
            let name = sig.ident.to_string();
            if leaf && matches!(vis, Visibility::Inherited) && !duplicates.contains(&name) {
                earlier_leaves.insert(name, sig.ident.span().start().line);
            }
        }
    }
}

#[derive(Default)]
struct Calls {
    methods: bool,
    found: HashSet<String>,
    shadowed: HashSet<String>,
}

impl<'ast> Visit<'ast> for Calls {
    fn visit_expr_call(&mut self, call: &'ast ExprCall) {
        if let Expr::Path(p) = &*call.func {
            let path = &p.path;
            if !self.methods {
                if let Some(name) = path.get_ident() {
                    self.found.insert(name.to_string());
                }
            } else if path.segments.len() == 2 && path.segments[0].ident == "Self" {
                self.found.insert(path.segments[1].ident.to_string());
            }
        }
        visit::visit_expr_call(self, call);
    }

    fn visit_expr_method_call(&mut self, call: &'ast ExprMethodCall) {
        if self.methods && matches!(&*call.receiver, Expr::Path(p) if p.path.is_ident("self")) {
            self.found.insert(call.method.to_string());
        }
        visit::visit_expr_method_call(self, call);
    }

    fn visit_pat_ident(&mut self, pat: &'ast PatIdent) {
        self.shadowed.insert(pat.ident.to_string());
        visit::visit_pat_ident(self, pat);
    }

    fn visit_item(&mut self, _: &'ast Item) {}
}
