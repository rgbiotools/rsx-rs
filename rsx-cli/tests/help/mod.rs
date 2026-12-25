// GPL-3.0-or-later
//! The options of a command with their defaults, as `rsx COMMAND --help` states them.

use std::collections::BTreeMap;
use std::process::Command;

use serde_json::Value;

/// The default of each option of a command, under the long name of the option.
///
/// A flag has the default `false`, and an option that says nothing about a default has `null`.
pub fn defaults_of(command: &str) -> BTreeMap<String, Value> {
    let output = Command::new(env!("CARGO_BIN_EXE_rsx"))
        .args([command, "--help"])
        .output()
        .expect("run rsx");
    assert!(output.status.success(), "rsx {command} --help");
    let help = String::from_utf8(output.stdout).expect("utf8 help");

    let mut defaults = BTreeMap::new();
    let mut option = String::new();
    let section = (help.lines())
        .skip_while(|line| *line != "Options:")
        .skip(1)
        .take_while(|line| line.is_empty() || line.starts_with(' '));
    for line in section {
        let text = line.trim_start();
        // The names of an option stand further left than any text about it.
        if line.len() - text.len() < 10
            && text.starts_with('-')
            && let Some((_, long)) = text.split_once("--")
        {
            let end = long.find([' ', '=']).unwrap_or(long.len());
            option = long[..end].to_string();
            let takes_value = long[end..].starts_with(" <");
            let default = if takes_value {
                Value::Null
            } else {
                Value::Bool(false)
            };
            defaults.insert(option.clone(), default);
        }
        if let Some((_, rest)) = line.split_once("[default: ")
            && let Some((default, _)) = rest.split_once(']')
        {
            let number = default.parse::<f64>();
            let value = number.map_or_else(|_| Value::from(default), Value::from);
            defaults.insert(option.clone(), value);
        }
    }
    assert!(!defaults.is_empty(), "no options in rsx {command} --help");
    defaults
}
