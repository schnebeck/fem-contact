// fem-contact - tests/cli.rs
// The command line program on an example deck and on wrong input.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use std::path::PathBuf;
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fem-solve"))
        .args(args)
        .output()
        .expect("fem-solve starts")
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fem-solve-test-{}", std::process::id()));
    std::fs::create_dir_all(&dir).expect("scratch directory");
    dir.join(name)
}

#[test]
fn solves_a_deck_and_writes_the_result_files() {
    let job = scratch("layers.inp");
    std::fs::copy("examples/layers.inp", &job).expect("copy deck");
    let stem = job.with_extension("");
    let out = run(&[stem.to_str().expect("path"), "--vtu"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    for extension in ["frd", "dat", "vtu"] {
        let written = std::fs::read_to_string(job.with_extension(extension)).expect("result file");
        assert!(!written.is_empty());
    }
}

#[test]
fn refused_deck_exits_with_one_and_names_the_line() {
    let job = scratch("contact.inp");
    let text = std::fs::read_to_string("examples/layers.inp").expect("deck");
    let broken = text.replace(
        "*STEP\n",
        "*CONTACT PAIR, INTERACTION=SI, TYPE=SURFACE TO SURFACE\nA, B\n*STEP\n",
    );
    std::fs::write(&job, broken).expect("write deck");
    let out = run(&[job.to_str().expect("path")]);
    assert_eq!(out.status.code(), Some(1));
    let message = String::from_utf8_lossy(&out.stderr);
    assert!(
        message.contains("line 355") && message.contains("*CONTACT PAIR"),
        "{message}"
    );
}

#[test]
fn wrong_command_lines_exit_with_two() {
    assert_eq!(run(&[]).status.code(), Some(2));
    assert_eq!(run(&["missing.inp"]).status.code(), Some(2));
    assert_eq!(run(&["a.inp", "--bogus"]).status.code(), Some(2));
}
