// fem-contact - src/ccx/vtu.rs
// Mesh and displacements as a VTK XML unstructured grid for ParaView and Salome.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! One ASCII .vtu file holds the nodes, the elements as VTK quadratic
//! tetrahedra (cell type 24, whose node order equals the CalculiX order),
//! the material number of every element and one displacement array per
//! step, named `U step 1`, `U step 2`, ...

use std::fmt::Write as _;

use super::deck::Deck;
use super::run::Outcome;

fn vectors(text: &mut String, name: &str, values: &[[f64; 3]]) {
    let _ = writeln!(
        text,
        "<DataArray type=\"Float64\" Name=\"{name}\" NumberOfComponents=\"3\" format=\"ascii\">"
    );
    for [x, y, z] in values {
        let _ = writeln!(text, "{x:e} {y:e} {z:e}");
    }
    text.push_str("</DataArray>\n");
}

/// The deck and the displacements of its steps as the text of a .vtu file.
pub fn vtu(deck: &Deck, outcomes: &[Outcome]) -> String {
    let mut text = String::from("<?xml version=\"1.0\"?>\n");
    text.push_str("<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n<UnstructuredGrid>\n");
    let (points, cells) = (deck.nodes.len(), deck.elements.len());
    let _ = writeln!(
        text,
        "<Piece NumberOfPoints=\"{points}\" NumberOfCells=\"{cells}\">"
    );
    text.push_str("<PointData>\n");
    for (at, outcome) in outcomes.iter().enumerate() {
        vectors(&mut text, &format!("U step {}", at + 1), &outcome.moves);
    }
    text.push_str("</PointData>\n<CellData>\n");
    text.push_str("<DataArray type=\"Int32\" Name=\"material\" format=\"ascii\">\n");
    for material in &deck.element_material {
        let _ = writeln!(text, "{}", material + 1);
    }
    text.push_str("</DataArray>\n</CellData>\n<Points>\n");
    vectors(&mut text, "Points", &deck.nodes);
    text.push_str(
        "</Points>\n<Cells>\n<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n",
    );
    for element in &deck.elements {
        let nodes: Vec<String> = element.iter().map(|node| node.to_string()).collect();
        let _ = writeln!(text, "{}", nodes.join(" "));
    }
    text.push_str("</DataArray>\n<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n");
    for at in 1..=cells {
        let _ = writeln!(text, "{}", 10 * at);
    }
    text.push_str("</DataArray>\n<DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n");
    for _ in 0..cells {
        text.push_str("24\n");
    }
    text.push_str("</DataArray>\n</Cells>\n</Piece>\n</UnstructuredGrid>\n</VTKFile>\n");
    text
}
