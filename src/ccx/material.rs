// fem-contact - src/ccx/material.rs
// Reading of materials and of the sections that give elements a material.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

use crate::element::Elastic;

use super::cards::{fail, real, Card, DeckError};
use super::read::Reader;

impl Reader {
    pub(super) fn material(&mut self, card: &Card) -> Result<(), DeckError> {
        card.allow(&["NAME"])?;
        let name = card.required("NAME")?.to_string();
        self.materials.push((name, None));
        Ok(())
    }

    pub(super) fn elastic(&mut self, card: &Card) -> Result<(), DeckError> {
        card.allow(&["TYPE"])?;
        if card.value("TYPE").is_some_and(|kind| kind != "ISO") {
            return fail(
                card.line,
                "only isotropic elasticity (TYPE=ISO) is supported",
            );
        }
        let Some(last) = self.materials.last_mut() else {
            return fail(card.line, "*ELASTIC outside a *MATERIAL");
        };
        let [row] = card.data.as_slice() else {
            return fail(
                card.line,
                "*ELASTIC needs exactly one line E, nu; temperature tables are not supported",
            );
        };
        let elastic = Elastic {
            modulus: real(row, 0)?,
            poisson: real(row, 1)?,
        };
        last.1 = Some(elastic);
        Ok(())
    }

    pub(super) fn section(&mut self, card: &Card) -> Result<(), DeckError> {
        card.allow(&["ELSET", "MATERIAL"])?;
        let name = card.required("MATERIAL")?;
        let Some(material) = self.materials.iter().position(|(known, _)| known == name) else {
            return fail(card.line, format!("material {name} is not defined"));
        };
        let set = card.required("ELSET")?;
        for element in self.elements.named(set, card.line)? {
            self.sections[element] = Some(material);
        }
        Ok(())
    }
}
