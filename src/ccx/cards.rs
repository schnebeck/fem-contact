// fem-contact - src/ccx/cards.rs
// Keyword cards of an input deck: keyword, parameters and data lines.
//
// Producer: Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// Generator: Claude Opus 5.5
//
// SPDX-FileCopyrightText: (C) 2026 Thorsten Schnebeck <thorsten.schnebeck@gmx.net>
// SPDX-License-Identifier: GPL-3.0-or-later

//! A card starts with a keyword line (`*KEYWORD, NAME=VALUE, FLAG`) and
//! holds the data lines up to the next keyword. Lines starting with `**`
//! are comments. A data line that ends with a comma continues on the next
//! line. Keywords, parameter names and values are taken in capitals, as
//! CalculiX does; data fields are split at commas and trimmed.

use std::fmt;

/// Why a deck is not run.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DeckError {
    /// Line of the deck, counted from 1; 0 for the deck as a whole.
    pub line: usize,
    pub message: String,
}

impl fmt::Display for DeckError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.line {
            0 => write!(out, "{}", self.message),
            line => write!(out, "line {line}: {}", self.message),
        }
    }
}

impl std::error::Error for DeckError {}

/// An error at the line.
pub fn fail<T>(line: usize, message: impl Into<String>) -> Result<T, DeckError> {
    Err(DeckError {
        line,
        message: message.into(),
    })
}

/// One data line split into fields.
#[derive(Debug, Clone, PartialEq)]
pub struct Data {
    pub line: usize,
    pub fields: Vec<String>,
}

/// A keyword with its parameters and data lines.
#[derive(Debug, Clone, PartialEq)]
pub struct Card {
    pub line: usize,
    pub keyword: String,
    pub parameters: Vec<(String, Option<String>)>,
    pub data: Vec<Data>,
}

impl Card {
    /// The value of the parameter, if given.
    pub fn value(&self, name: &str) -> Option<&str> {
        let found = self.parameters.iter().find(|(key, _)| key == name);
        found.and_then(|(_, value)| value.as_deref())
    }

    /// Whether the parameter is given, with or without a value.
    pub fn has(&self, name: &str) -> bool {
        self.parameters.iter().any(|(key, _)| key == name)
    }

    /// Refuses parameters outside `known`.
    pub fn allow(&self, known: &[&str]) -> Result<(), DeckError> {
        for (key, _) in &self.parameters {
            if !known.contains(&key.as_str()) {
                let message = format!("*{}: the parameter {key} is not supported", self.keyword);
                return fail(self.line, message);
            }
        }
        Ok(())
    }

    /// The value of a parameter that must be given.
    pub fn required(&self, name: &str) -> Result<&str, DeckError> {
        match self.value(name) {
            Some(value) => Ok(value),
            None => fail(self.line, format!("*{} needs {name}=", self.keyword)),
        }
    }
}

fn header(line: usize, text: &str) -> Card {
    let mut parts = text[1..].split(',');
    let keyword = parts.next().unwrap_or("").trim().to_ascii_uppercase();
    let parameters = parts
        .map(|part| {
            let mut pair = part.splitn(2, '=');
            let key = pair.next().unwrap_or("").trim().to_ascii_uppercase();
            let value = pair.next().map(|value| value.trim().to_ascii_uppercase());
            (key, value)
        })
        .filter(|(key, _)| !key.is_empty())
        .collect();
    Card {
        line,
        keyword,
        parameters,
        data: Vec::new(),
    }
}

/// The cards of the deck in their order.
pub fn cards(text: &str) -> Result<Vec<Card>, DeckError> {
    let mut found: Vec<Card> = Vec::new();
    let mut open = false;
    for (index, raw) in text.lines().enumerate() {
        let number = index + 1;
        let line = raw.trim();
        if line.is_empty() || line.starts_with("**") {
            continue;
        }
        if line.starts_with('*') {
            found.push(header(number, line));
            open = false;
            continue;
        }
        let Some(card) = found.last_mut() else {
            return fail(number, "data before the first keyword");
        };
        let fields = line.split(',').map(|field| field.trim().to_string());
        if open {
            if let Some(last) = card.data.last_mut() {
                last.fields.extend(fields);
            }
        } else {
            card.data.push(Data {
                line: number,
                fields: fields.collect(),
            });
        }
        open = line.ends_with(',');
        if let Some(last) = card.data.last_mut() {
            last.fields.retain(|field| !field.is_empty());
        }
    }
    Ok(found)
}

/// A real number of the data line.
pub fn real(data: &Data, at: usize) -> Result<f64, DeckError> {
    let field = data.fields.get(at).map(String::as_str).unwrap_or("");
    let cleaned = field.replace(['d', 'D'], "e");
    match cleaned.parse::<f64>() {
        Ok(value) if value.is_finite() => Ok(value),
        _ => fail(data.line, format!("'{field}' is not a number")),
    }
}

/// A whole number of the data line.
pub fn whole(data: &Data, at: usize) -> Result<u64, DeckError> {
    let field = data.fields.get(at).map(String::as_str).unwrap_or("");
    match field.parse::<u64>() {
        Ok(value) => Ok(value),
        Err(_) => fail(data.line, format!("'{field}' is not a whole number")),
    }
}
