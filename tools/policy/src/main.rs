use std::collections::HashSet;
use std::env;
use std::fs;
use std::path::Path;

use syn::spanned::Spanned;
use syn::visit::{self, Visit};
use syn::{Attribute, Expr, Item, Lit, Meta, UseTree, Visibility};

mod order;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut errors = Vec::new();
    let mut paths = env::args_os().skip(1).peekable();
    if paths.peek().is_none() {
        return Err("expected source or documentation paths".into());
    }
    for path in paths {
        check_path(Path::new(&path), &mut errors)?;
    }
    for error in &errors {
        eprintln!("{error}");
    }
    if !errors.is_empty() {
        std::process::exit(1);
    }
    Ok(())
}

fn check_path(path: &Path, errors: &mut Vec<String>) -> Result<(), Box<dyn std::error::Error>> {
    if path.is_dir() {
        for entry in fs::read_dir(path)? {
            let entry = entry?;
            let kind = entry.file_type()?;
            if kind.is_symlink()
                || (kind.is_dir() && matches!(entry.file_name().to_str(), Some(".git" | "target")))
            {
                continue;
            }
            check_path(&entry.path(), errors)?;
        }
    } else if path.extension().is_some_and(|ext| ext == "rs") {
        let source = fs::read_to_string(path)?;
        let file = syn::parse_file(&source)?;
        let mut checker = Checker {
            path,
            lines: source.lines().collect(),
            errors,
        };
        checker.file_layout(&file.items);
        checker.visit_file(&file);
    } else if path.extension().is_some_and(|ext| ext == "md") {
        for (line, text) in fs::read_to_string(path)?.lines().enumerate() {
            if contains_unread(text) {
                errors.push(format!(
                    "{}:{}: describe the buffer state directly",
                    path.display(),
                    line + 1
                ));
            }
        }
    }
    Ok(())
}

struct Checker<'a> {
    path: &'a Path,
    lines: Vec<&'a str>,
    errors: &'a mut Vec<String>,
}

impl Checker<'_> {
    fn file_layout(&mut self, items: &[Item]) {
        let child = items.iter().find_map(|item| match item {
            Item::Mod(m) if !test_only(&m.attrs) => Some(m),
            _ => None,
        });
        match (self.path.file_name().and_then(|p| p.to_str()), child) {
            (Some("mod.rs"), None) => self.error(1, "use a named file for a leaf module"),
            (Some("lib.rs" | "main.rs" | "mod.rs"), _) | (_, None) => {}
            (_, Some(module)) => {
                self.error(
                    module.ident.span().start().line,
                    "use a directory and mod.rs for child modules",
                );
            }
        }
    }

    fn declarations(&mut self, items: &[Item]) {
        let children: HashSet<_> = items
            .iter()
            .filter_map(|item| match item {
                Item::Mod(m) => Some(m.ident.to_string()),
                _ => None,
            })
            .collect();
        let mut previous = None;
        let mut test_module_seen = false;
        let mut production_item_seen = false;
        for item in items {
            let line = item.span().start().line;
            if matches!(item, Item::Mod(m) if test_only(&m.attrs)) {
                test_module_seen = true;
                continue;
            }
            if test_module_seen {
                self.error(line, "place test modules after production items");
                break;
            }
            let group = match item {
                Item::Use(u) => {
                    let public = !matches!(u.vis, Visibility::Inherited);
                    let mut roots = Vec::new();
                    roots_of(&u.tree, &mut roots);
                    if public && roots.iter().any(|root| children.contains(root)) {
                        self.error(line, "re-export local children with self::");
                    }
                    let categories: HashSet<_> = roots
                        .iter()
                        .map(|s| match s.as_str() {
                            "std" | "core" | "alloc" => 0,
                            "self" | "super" | "crate" => 5,
                            root if children.contains(root) => 5,
                            _ => 2,
                        })
                        .collect();
                    if categories.len() != 1 {
                        self.error(line, "separate import origins");
                        continue;
                    }
                    categories.into_iter().next().unwrap() + u8::from(!public)
                }
                Item::Mod(m) if m.content.is_none() => 4,
                // macro_rules! uses textual scope: a definition may need to
                // precede the child modules that invoke it. An invocation is
                // still a production item and must not receive this exemption.
                Item::Macro(m) if m.ident.is_some() && m.mac.path.is_ident("macro_rules") => {
                    continue;
                }
                _ => {
                    production_item_seen = true;
                    continue;
                }
            };
            if production_item_seen {
                self.error(
                    line,
                    "place imports and child declarations before production items",
                );
            }
            if let Some((before, end)) = previous {
                if group < before {
                    self.error(
                        line,
                        "order std, external, modules, local; place re-exports first",
                    );
                } else if group != before
                    && !self
                        .lines
                        .get(end..line.saturating_sub(1))
                        .is_some_and(|gap| gap.iter().any(|l| l.trim().is_empty()))
                {
                    self.error(line, "separate declaration groups with a blank line");
                }
            }
            previous = Some((group, item.span().end().line));
        }
    }

    fn error(&mut self, line: usize, message: &str) {
        self.errors
            .push(format!("{}:{line}: {message}", self.path.display()));
    }
}

fn roots_of(tree: &UseTree, roots: &mut Vec<String>) {
    match tree {
        UseTree::Path(p) => roots.push(p.ident.to_string()),
        UseTree::Name(p) => roots.push(p.ident.to_string()),
        UseTree::Rename(p) => roots.push(p.ident.to_string()),
        UseTree::Group(g) => g.items.iter().for_each(|t| roots_of(t, roots)),
        UseTree::Glob(_) => {}
    }
}

fn test_only(attrs: &[Attribute]) -> bool {
    attrs.iter().any(|a| {
        a.path().is_ident("cfg") && a.parse_args::<Meta>().is_ok_and(|cfg| requires_test(&cfg))
    })
}

fn requires_test(condition: &Meta) -> bool {
    if condition.path().is_ident("test") {
        return true;
    }
    let Meta::List(list) = condition else {
        return false;
    };
    let Ok(args) =
        list.parse_args_with(syn::punctuated::Punctuated::<Meta, syn::Token![,]>::parse_terminated)
    else {
        return false;
    };
    (list.path.is_ident("all") && args.iter().any(requires_test))
        || (list.path.is_ident("any") && !args.is_empty() && args.iter().all(requires_test))
}

impl<'ast> Visit<'ast> for Checker<'_> {
    fn visit_file(&mut self, file: &'ast syn::File) {
        self.declarations(&file.items);
        self.free_helpers(&file.items);
        visit::visit_file(self, file);
    }

    fn visit_item_mod(&mut self, module: &'ast syn::ItemMod) {
        if let Some((_, items)) = &module.content {
            self.declarations(items);
            self.free_helpers(items);
        }
        visit::visit_item_mod(self, module);
    }

    fn visit_item_impl(&mut self, item: &'ast syn::ItemImpl) {
        if item.trait_.is_none() {
            self.inherent_helpers(&item.items);
        }
        visit::visit_item_impl(self, item);
    }

    fn visit_attribute(&mut self, attr: &'ast Attribute) {
        if let Meta::NameValue(value) = &attr.meta {
            if value.path.is_ident("doc") {
                if let Expr::Lit(literal) = &value.value {
                    if let Lit::Str(doc) = &literal.lit {
                        if contains_unread(&doc.value()) {
                            self.error(
                                attr.span().start().line,
                                "describe the buffer state directly in rustdoc",
                            );
                        }
                    }
                }
            }
        }
    }
}

fn contains_unread(text: &str) -> bool {
    text.split(|c: char| !c.is_alphanumeric() && c != '_')
        .any(|word| word.eq_ignore_ascii_case("unread"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn groups_respect_attributes_and_multiline_imports() {
        assert!(errors("use std::{\n io,\n fmt\n};\n\n#[cfg(unix)]\nuse external::Thing;\n\nmod inner;\n\npub use self::inner::Thing;", "mod.rs").is_empty());
        assert!(!errors("use external::T;\nuse std::io;", "lib.rs").is_empty());
    }

    #[test]
    fn adjacent_groups_on_one_line_report_a_diagnostic() {
        assert_eq!(errors("use std::io; mod child;", "lib.rs").len(), 1);
    }

    #[test]
    fn imports_after_functions_are_rejected() {
        assert_eq!(errors("fn f() {}\nuse std::io;", "lib.rs").len(), 1);
    }

    #[test]
    fn a_macro_definition_can_precede_its_child_modules() {
        assert!(errors(
            "macro_rules! shared { () => {} }\nmod child;\n\npub use self::child::Item;",
            "mod.rs",
        )
        .is_empty());
    }

    #[test]
    fn a_macro_invocation_does_not_exempt_later_imports() {
        assert_eq!(
            errors("generate!();\nuse std::io;", "lib.rs"),
            ["lib.rs:2: place imports and child declarations before production items"],
        );
    }

    #[test]
    fn a_macro_definition_does_not_reset_function_ordering() {
        assert_eq!(
            errors(
                "fn f() {}\nmacro_rules! shared { () => {} }\nmod child;",
                "lib.rs"
            ),
            ["lib.rs:3: place imports and child declarations before production items"],
        );
    }

    #[test]
    fn local_reexports_and_module_layout_are_checked() {
        let errors = errors("mod inner;\n\npub use inner::Item;", "outer.rs");
        assert_eq!(errors.len(), 2);
    }

    #[test]
    fn flags_production_after_tests_and_doc_words_only() {
        let errors = errors(
            "#[cfg(test)] mod tests {}\n/// Unread bytes.\nfn f() { let _ = \"unread\"; }",
            "lib.rs",
        );
        assert_eq!(errors.len(), 2);
    }
    #[test]
    fn a_private_leaf_method_follows_its_caller() {
        let diagnostics = errors(
            "impl T { fn helper(&self) {} fn run(&self) { self.helper(); } }",
            "reader.rs",
        );
        assert_eq!(
            diagnostics,
            ["reader.rs:1: place private helper helper after caller run"]
        );
    }

    #[test]
    fn mutually_recursive_methods_impose_no_order() {
        assert!(errors(
            "impl T { fn a(&self) { self.b() } fn b(&self) { self.a() } }",
            "reader.rs",
        )
        .is_empty());
    }

    #[test]
    fn test_setup_follows_its_test() {
        assert_eq!(
            errors(
                "#[cfg(test)] mod tests { fn setup() {} #[test] fn reads() { setup() } }",
                "reader.rs"
            )
            .len(),
            1
        );
    }

    #[test]
    fn a_target_specific_test_module_is_still_a_test_module() {
        assert!(errors("#[cfg(all(test, unix))] mod tests;", "reader.rs").is_empty());
        assert!(!errors("#[cfg(any(test, unix))] mod reader;", "outer.rs").is_empty());
    }

    fn errors(source: &str, path: &str) -> Vec<String> {
        let mut errors = Vec::new();
        let file = syn::parse_file(source).unwrap();
        let mut checker = Checker {
            path: Path::new(path),
            lines: source.lines().collect(),
            errors: &mut errors,
        };
        checker.file_layout(&file.items);
        checker.visit_file(&file);
        errors
    }
}
