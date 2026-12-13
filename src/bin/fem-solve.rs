// fem-contact - src/bin/fem-solve.rs
// Command line program: solves a CalculiX input deck and writes .frd, .dat and .vtu files.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! `fem-solve job.inp` (or `fem-solve job`) reads the deck, solves every
//! step and writes `job.frd` and `job.dat` beside it, with `--vtu` also
//! `job.vtu`. Exit codes: 0 for success, 1 when the deck is refused or the
//! solver fails, 2 for a wrong command line or an unreadable file.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use fem_contact::ccx::{dat, frd, read, run, vtu, ReadOptions};
use fem_contact::Limits;

const USAGE: &str = "\
usage: fem-solve <job.inp> [--vtu] [--c3d4-as-c3d10]
  writes <job>.frd (displacements of every step) and <job>.dat (*NODE PRINT tables)
  --vtu             also write <job>.vtu (mesh and displacements for ParaView and Salome)
  --c3d4-as-c3d10   turn C3D4 elements into C3D10 with straight edges instead of refusing them;
                    the results then differ from those of C3D4
";

fn fail(code: u8, message: String) -> ExitCode {
    eprintln!("fem-solve: {message}");
    ExitCode::from(code)
}

fn main() -> ExitCode {
    let mut job = None;
    let mut options = ReadOptions::default();
    let mut with_vtu = false;
    for word in std::env::args().skip(1) {
        match word.as_str() {
            "--vtu" => with_vtu = true,
            "--c3d4-as-c3d10" => options.linear_as_quadratic = true,
            "-h" | "--help" | "help" => {
                print!("{USAGE}");
                return ExitCode::SUCCESS;
            }
            "--version" | "-V" => {
                println!("fem-solve {}", env!("CARGO_PKG_VERSION"));
                return ExitCode::SUCCESS;
            }
            other if other.starts_with('-') || job.is_some() => {
                eprint!("{USAGE}");
                return fail(2, format!("unexpected argument '{other}'"));
            }
            other => job = Some(other.to_string()),
        }
    }
    let Some(job) = job else {
        eprint!("{USAGE}");
        return ExitCode::from(2);
    };
    let mut path = PathBuf::from(&job);
    if path.extension().is_none() {
        path.set_extension("inp");
    }
    let text = match std::fs::read_to_string(&path) {
        Ok(text) => text,
        Err(error) => return fail(2, format!("cannot read {}: {error}", path.display())),
    };
    let started = Instant::now();
    let deck = match read(&text, &options) {
        Ok(deck) => deck,
        Err(error) => return fail(1, format!("{}: {error}", path.display())),
    };
    for note in &deck.notes {
        println!("note: {note}");
    }
    let outcomes = match run(&deck, &Limits::default()) {
        Ok(outcomes) => outcomes,
        Err(error) => return fail(1, format!("{}: {error}", path.display())),
    };
    let nodes = deck.nodes.len();
    let elements = deck.elements.len();
    let steps = outcomes.len();
    let seconds = started.elapsed().as_secs_f64();
    println!("{nodes} nodes, {elements} C3D10 elements, {steps} steps solved in {seconds:.2} s");
    let mut files = vec![
        ("frd", frd(&deck, &outcomes)),
        ("dat", dat(&deck, &outcomes)),
    ];
    if with_vtu {
        files.push(("vtu", vtu(&deck, &outcomes)));
    }
    for (extension, content) in files {
        let target = path.with_extension(extension);
        if let Err(error) = std::fs::write(&target, content) {
            return fail(2, format!("cannot write {}: {error}", target.display()));
        }
        println!("wrote {}", target.display());
    }
    ExitCode::SUCCESS
}
