// GPL-3.0-or-later
//! The command reference, the R and the Python package state the defaults of the command line.
//!
//! `rsx-python/src/lib.rs` takes them from `rsx_core::defaults`. The other files hold numbers that
//! the compiler does not see: the tables of the command reference, the functions of R with their
//! manual pages, and the type stubs, the table object and the command line of Python.

mod help;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use serde_json::Value;

/// The commands that both packages run.
const COMMANDS: [&str; 8] = [
    "process", "freq", "distrib", "signif", "triage", "depth", "merge", "pca",
];

/// Parameters without a counterpart: the way to the median, which gives the same numbers, and how
/// the table object of Python takes its settings.
const WITHOUT_OPTION: [&str; 3] = ["streaming", "params", "k"];

/// Read a file of the repository.
fn source(path: &str) -> String {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    fs::read_to_string(root.join(path)).unwrap_or_else(|error| panic!("{path}: {error}"))
}

/// The parameters between the parenthesis at the start of `text` and the one that closes it.
fn parameters(text: &str) -> Vec<&str> {
    let (mut depth, mut quoted, mut from) = (0, false, 1);
    let mut found = Vec::new();
    for (at, sign) in text.char_indices() {
        match sign {
            '"' => quoted = !quoted,
            _ if quoted => {}
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => depth -= 1,
            _ => {}
        }
        if depth == 0 || depth == 1 && sign == ',' && !quoted {
            found.push(text[from..at].trim());
            from = at + 1;
        }
        if depth == 0 {
            return found;
        }
    }
    panic!("the list of parameters does not end");
}

/// A value of R or Python as JSON. `None`, an empty text and the name of another parameter
/// become `null`.
fn value_of(text: &str) -> Value {
    match text {
        "\"\"" => Value::Null,
        "TRUE" | "True" => Value::Bool(true),
        "FALSE" | "False" => Value::Bool(false),
        _ if text.starts_with('"') => Value::from(text.trim_matches('"')),
        _ => {
            let digits = text.trim_end_matches('L').replace('_', "");
            digits.parse::<f64>().map_or(Value::Null, Value::from)
        }
    }
}

/// Compare the defaults of `parameters` with those of the options, and return how many there are.
fn compare(place: &str, parameters: &[&str], options: &BTreeMap<String, Value>) -> usize {
    let mut compared = 0;
    for parameter in parameters {
        let Some((name, default)) = parameter.split_once('=') else {
            continue;
        };
        let name = name.split(':').next().unwrap_or_default().trim();
        let default = default.trim();
        // R has no missing integer for these two: 0 leaves the choice to the library.
        let up_to_library = default == "0L" && ["buffer_size", "n_components"].contains(&name);
        if WITHOUT_OPTION.contains(&name) || up_to_library {
            continue;
        }
        let option = match name {
            "group1" | "group2" => "groups".to_string(),
            "n_components" => "components".to_string(),
            "output_bayes" => "bayes".to_string(),
            "prior" => "prior-probability".to_string(),
            "linked_prob" => "linked-probability".to_string(),
            _ => name.replace('_', "-"),
        };
        let expected = (options.get(&option)).unwrap_or_else(|| panic!("{place}: no --{option}"));
        assert_eq!(value_of(default), *expected, "{place}: {name}");
        compared += 1;
    }
    compared
}

/// The options in the first table of a section of the command reference, with their defaults.
fn options_in_the_reference(section: &str) -> BTreeMap<&str, &str> {
    let rows = (section.lines())
        .skip_while(|line| !line.starts_with("| Flag "))
        .take_while(|line| line.starts_with('|'));
    rows.filter_map(|row| {
        let mut cells = row.trim_matches('|').splitn(3, '|').map(str::trim);
        let (_, long) = cells.next()?.split_once("=--")?;
        Some((long.trim_end_matches('='), cells.next()?.trim_matches('=')))
    })
    .collect()
}

#[test]
fn command_reference_has_every_option_with_its_default() {
    let path = "docs/orgmode/reference/commands.org";
    let text = source(path);
    let sections: BTreeMap<&str, &str> = (text.split("\n* ").skip(1))
        .filter_map(|section| section.split_once('\n'))
        .collect();
    let priors = options_in_the_reference(sections["priors"]);
    let run_files = [
        "help",
        "profile",
        "write-hydrated-profile",
        "reproducibility-archive",
        "write-citations",
        "no-cite",
    ];
    let mut compared = 0;
    for (command, section) in &sections {
        // The library behind `map` is not in every build
        if ["priors", "mcp"].contains(command) || *command == "map" && !cfg!(feature = "map") {
            continue;
        }
        let mut documented = options_in_the_reference(section);
        let mut options = help::defaults_of(command);
        options.retain(|option, _| !run_files.contains(&option.as_str()));
        if options.contains_key("bf-null-alpha") {
            documented.extend(&priors);
        }
        let names: Vec<&str> = options.keys().map(String::as_str).collect();
        let found: Vec<&str> = documented.keys().copied().collect();
        assert_eq!(found, names, "{path}: the options of {command}");
        for (option, default) in &options {
            let stated = documented[option.as_str()];
            let number = stated.replace(',', "").parse::<f64>();
            let value = match stated {
                "false" => Value::Bool(false),
                _ => number.map_or_else(|_| Value::from(stated), Value::from),
            };
            // Without a default the text says who decides, for example "auto"
            let agrees = value == *default || default.is_null() && value.is_string();
            assert!(
                agrees,
                "{path}: {command} --{option}: {stated}, not {default}"
            );
            compared += usize::from(!default.is_null());
        }
    }
    assert!(compared >= 140, "{path}: {compared} defaults");
}

#[test]
fn r_functions_and_their_manual_have_the_defaults_of_the_command_line() {
    let functions = "rsx-r/R/lowlevel.R".to_string();
    for command in COMMANDS {
        let options = help::defaults_of(command);
        let manual = format!("rsx-r/man/rsx_{command}.Rd");
        let compared = [
            (&functions, format!("\nrsx_{command} <- function(")),
            (&manual, format!("\nrsx_{command}(")),
        ]
        .map(|(path, start)| {
            let text = source(path);
            let at = (text.find(&start)).unwrap_or_else(|| panic!("{path}: no rsx_{command}"));
            let list = parameters(&text[at + start.len() - 1..]);
            compare(&format!("{path}: rsx_{command}"), &list, &options)
        });
        assert_eq!(compared[0], compared[1], "rsx_{command} and its manual");
        assert!(compared[0] > 0, "rsx_{command}");
    }
}

#[test]
fn python_functions_have_the_defaults_of_the_command_line() {
    let stubs = "rsx-python/pyrsx.pyi";
    let methods = "rsx-python/python/pyrsx/api/markers.py";
    // The functions, those that take or give Arrow tables, and the methods of the table object.
    for (path, at_least) in [(stubs, 180), (methods, 14)] {
        let text = source(path);
        let mut compared = 0;
        for (at, _) in text.match_indices("def ") {
            let rest = &text[at + 4..];
            let end = rest.find('(').unwrap_or_default();
            let name = &rest[..end];
            let command = name.split("_to_arrow").next().unwrap_or(name);
            let command = command.trim_end_matches("_from_arrow");
            if COMMANDS.contains(&command) {
                let options = help::defaults_of(command);
                compared += compare(
                    &format!("{path}: {name}"),
                    &parameters(&rest[end..]),
                    &options,
                );
            }
        }
        assert!(compared >= at_least, "{path}: {compared} defaults");
    }
}

#[test]
fn python_settings_of_triage_have_the_defaults_of_the_command_line() {
    // The class also holds the correction and the test, which `triage` does not offer.
    let mut options = help::defaults_of("signif");
    options.extend(help::defaults_of("triage"));
    for path in [
        "rsx-python/pyrsx.pyi",
        "rsx-python/python/pyrsx/api/params.py",
    ] {
        let text = source(path);
        let (_, class) = (text.split_once("\nclass TriageParams:\n"))
            .unwrap_or_else(|| panic!("{path}: no TriageParams"));
        let fields: Vec<&str> = (class.lines())
            .take_while(|line| line.is_empty() || line.starts_with(' '))
            .map(str::trim)
            .filter(|line| line.contains(": ") && line.contains(" = "))
            .collect();
        let compared = compare(&format!("{path}: TriageParams"), &fields, &options);
        assert!(compared >= 25, "{path}: {compared} defaults");
    }
}

/// The option that a call of `click.option` declares, as `name = default`.
fn click_option(parameters: &[&str]) -> Option<String> {
    let name = (parameters.iter()).find_map(|text| text.strip_prefix("\"--"))?;
    let default = (parameters.iter()).find_map(|text| match *text {
        "is_flag=True" => Some("False"),
        _ => text.strip_prefix("default="),
    })?;
    Some(format!("{} = {default}", name.trim_end_matches('"')))
}

#[test]
fn python_command_line_has_the_defaults_of_the_command_line() {
    let path = "rsx-python/python/pyrsx/cli.py";
    let text = source(path);
    let mut blocks = text.split("\n@main.command()\n");
    // The first block declares the priors, some of them as pairs of a name and a default.
    let priors = blocks.next().unwrap_or_default();
    let pairs = (priors.match_indices("(\"--")).filter_map(|(at, _)| {
        let pair = parameters(&priors[at..]);
        (pair.len() == 2).then(|| format!("{} = {}", pair[0].trim_matches(['"', '-']), pair[1]))
    });
    let options = |block: &str| -> Vec<String> {
        let start = "click.option";
        (block.match_indices("click.option("))
            .filter_map(|(at, _)| click_option(&parameters(&block[at + start.len()..])))
            .collect()
    };
    let mut declared = vec![("distrib", options(priors))];
    declared[0].1.extend(pairs);
    for block in blocks {
        let (_, rest) = block.split_once("\ndef ").expect("a function");
        let (command, _) = rest.split_once('(').expect("its parameters");
        declared.push((command, options(block)));
    }
    let mut compared = 0;
    for (command, declared) in &declared {
        let declared: Vec<&str> = declared.iter().map(String::as_str).collect();
        let place = format!("{path}: {command}");
        compared += compare(&place, &declared, &help::defaults_of(command));
    }
    assert!(compared >= 40, "{path}: {compared} defaults");
}

/// What `help()` prints of a function of the module is a text of its own, because the compiler
/// can only show a default that is a literal.
#[test]
fn python_help_shows_the_defaults_of_the_command_line() {
    let path = "rsx-python/src/lib.rs";
    let text = source(path);
    let mut compared = 0;
    for block in text.split("#[pyfunction]\n").skip(1) {
        let (_, signature) = block.split_once("signature = ").expect("a signature");
        let (_, shown) = (signature.split_once("text_signature = ")).expect("a text for help()");
        let (_, name) = shown.split_once("\nfn ").expect("a function");
        let name = name.split('(').next().unwrap_or_default();
        let shown = parameters(shown.trim_start_matches(['r', '#', '"']));
        let names = |list: &[&str]| -> Vec<String> {
            let name = |text: &&str| text.split('=').next().unwrap_or_default().to_string();
            list.iter().map(name).collect()
        };
        assert_eq!(
            names(&shown),
            names(&parameters(signature)),
            "{path}: {name}"
        );
        let command = name.split("_to_arrow").next().unwrap_or(name);
        let command = command.trim_end_matches("_from_arrow");
        compared += compare(
            &format!("{path}: {name}"),
            &shown,
            &help::defaults_of(command),
        );
    }
    assert!(compared >= 180, "{path}: {compared} defaults");
}

#[test]
fn python_module_names_the_constants() {
    let path = "rsx-python/src/lib.rs";
    let text = source(path);
    let start = "#[pyo3(signature = ";
    let mut compared = 0;
    for (at, _) in text.match_indices(start) {
        for parameter in parameters(&text[at + start.len()..]) {
            if let Some((name, default)) = parameter.split_once('=') {
                let named = default.starts_with("defaults::");
                assert!(
                    named || ["None", "false", "\"\""].contains(&default),
                    "{path}: {name} has a default of its own, {default}"
                );
                compared += usize::from(named);
            }
        }
    }
    assert!(compared >= 100, "{path}: {compared} defaults");
}
