# fem-contact

**Deutsch** · [English](README.md)

> **fem-contact** – statische Finite Elemente mit Reibkontakt, Balken und Vorspannung, in reinem Rust

Wie verformen sich elastische Bauteile, die aufeinander drücken, haften, rutschen oder voneinander abheben? Diese
Frage beantwortet `fem-contact`. Die Bauteile beschreibt man als Netz aus quadratischen Tetraedern und verbindet
sie über Kontaktpaare, Kopplungen und Balken; dann rechnet man einen oder mehrere Lastschritte. Die Bibliothek
ermittelt, welche Paare sich berühren, welche haften und welche gleiten, und liefert Verschiebungen,
Auflagerreaktionen, Kontaktpressungen und die Kräfte in jedem Balken.

Entstanden ist sie als FE-Kern des Schraubenverbindungs-Programms MCalc. Dort rechnet sie verspannte
Plattenpakete mit vorgespannten Schrauben, teilweises Abheben der Trennfugen und Gleiten unter Querkraft. Diese
Bibliothek enthält den allgemeinen Teil dieses Kerns; was nur für Schraubenverbindungen gilt, ist dort geblieben.

## Was sie kann

- **Quadratische Volumenelemente:** Zehn-Knoten-Tetraeder mit Vier-Punkt-Integration, je Element ein isotroper,
  linear elastischer Werkstoff. `quadratic()` macht aus einem Netz linearer Tetraeder, etwa von
  [tet-mesher](https://github.com/schnebeck/tet-mesher), Zehn-Knoten-Elemente.
- **Kontaktpaare:** Ein Paar verbindet zwei deckungsgleiche Knoten zweier Körper und hat eine eigene Normale,
  Fläche, Federsteifigkeit und Reibungszahl. Eine Seite darf auch ein Punkt auf einer Sechs-Knoten-Fläche sein,
  wenn die Netze an der Stelle nicht zueinander passen. `node_areas()` berechnet, für welche Fläche jeder Knoten
  einer Fläche steht.
- **Reibung nach Coulomb:** Ein geschlossenes Paar haftet, bis sein Schub μ mal Pressung erreicht, und gleitet
  darüber. Kehrt ein gleitendes Paar um, haftet es ab dem Umkehrpunkt wieder; der Schlupf eines Lastschritts ist
  der Ausgangszustand des nächsten.
- **Lastschritte:** Jeder Schritt hat eigene Lasten. Kontaktzustand und Schlupf gehen von Schritt zu Schritt über,
  so folgen Belasten, Entlasten und Umkehren der Reibgeschichte.
- **Balken mit Vorspannung:** Timoshenko-Balken zwischen den Bezugspunkten zweier Kopplungen, in beliebiger
  Richtung. Ein Balken mit Vorspannkraft wird vor den Lastschritten in einem eigenen Schritt angezogen und behält
  die Vorspannung danach, wie eine Schraube.
- **Kopplungen und Lager:** starre Kopplungen, verteilende Kopplungen (in anderen Programmen RBE3 genannt), feste
  oder vorgegebene Verschiebungen und Lager in einem eigenen Achsensystem je Knoten für schräge oder radiale
  Lagerungen.
- **Nachprüfbare Ergebnisse:** Verschiebungen, Bewegung der Bezugspunkte, Reaktion an jedem Lager, Pressung, Schub,
  Spalt und Zustand (offen, haftend, gleitend) jedes Paars, Endkräfte jedes Balkens, Knotenkräfte jedes Elements
  und Schnittkräfte eines freigeschnittenen Teils.
- **Schnelle Runden:** Die Elementmatrix wird einmal aufgebaut. Weil die Plätze aller Kontaktfedern und Balken
  vorab feststehen, werden Ordnung und symbolischer Teil der dünnbesetzten Cholesky-Zerlegung (aus `faer`) nur
  einmal berechnet; jede Kontaktrunde ist danach eine reine numerische Faktorisierung.
- **Parallel und steuerbar:** Aufbau und Zerlegung laufen auf einem Thread-Pool mit einem Thread je physischem
  Kern. Über einen `Stop`-Griff lässt sich eine laufende Rechnung beenden und ihr Stand abfragen; Zeit- und
  Größengrenzen fangen ausufernde Modelle ab.
- **Offene Stufen:** Wer seine Lastschritte selbst führt, setzt auf `fem_contact::kernel` auf: Aufbau, feste
  Plätze und Kontaktrunden, in die das eigene Programm Kräfte einspeist und deren Ende es selbst bestimmen kann.

## Was sie voraussetzt und wo ihre Grenzen liegen

`fem-contact` deckt einen klar umrissenen Teil der Strukturmechanik ab, diesen aber gründlich:

- **Lineare Elastizität, kleine Verschiebungen.** Die Werkstoffe sind isotrop und linear, die Geometrie bleibt
  unverformt. Plastizität, große Rotationen, Dynamik und Temperatur gehören nicht dazu.
- **Kontakt Knoten auf Knoten.** Die Paare legt der Aufrufer fest, und sie bleiben während der Rechnung
  beieinander. Das passt zu deckungsgleichen Netzen und kleinem Gleitweg. Eine Kontaktsuche gibt es nicht; Teile,
  die weit gegenüber ihrer Netzweite gleiten, brauchen neue Paare in einem neuen Modell.
- **Federn als Kontakt.** Ein geschlossenes Paar dringt um Pressung durch Steifigkeit ein. Die voreingestellte
  Steifigkeit von 2·10⁶ N/mm³ (für N und mm) hält das bei üblichen Pressungen in Stahl unter einem Mikrometer.
- **Pressung je Fläche, nicht je Knoten.** Auf quadratischen Flächen wechselt die Pressung einzelner Paare zwischen
  Eck- und Mittenknoten. Summen wie Klemm- und Reibkraft sowie die über eine Fläche gemittelte Pressung stimmen;
  Pressungsfelder liest man daher als solche Mittelwerte.
- **Gleitende Paare behalten eine Spur Steifigkeit.** Ein gleitendes Paar behält 10⁻⁷ seiner Steifigkeit in der
  Tangentialebene, damit ein nur durch Reibung gehaltener Körper gehalten bleibt. Bei langem Gleitweg kommt dadurch
  eine kleine Kraft zur Coulomb-Grenze hinzu.
- **Ausgleich in Runden.** Ein Lastschritt braucht höchstens 40 Runden. Stellt sich der Gleitzustand nicht ein,
  rechnet die Bibliothek mit haftenden Paaren erneut und weist das aus, oder sie meldet auf Wunsch einen Fehler.
- **Balken biegen sich in beiden Ebenen gleich.** Der Querschnitt hat eine Biegesteifigkeit, wie Rundstäbe und
  Schrauben.
- **Kein Vernetzer, keine Dateiformate.** Das Netz bringt der Aufrufer mit; die Ergebnisse sind gewöhnliche
  Rust-Werte.

## Verwendung

```toml
[dependencies]
fem-contact = { git = "https://github.com/schnebeck/fem-contact" }
```

Ein Kontaktmodell in Kurzform; das vollständige Programm steht in [examples/two_blocks.rs](examples/two_blocks.rs):

```rust
use fem_contact::{analyse, node_areas, ContactState, Dof, Model, Options, Pair, Step, DEFAULT_STIFFNESS};

// nodes and ten-node elements of two blocks, the lower top face meeting the upper bottom face
let mut model = Model::uniform(nodes, elements, steel);
let areas = node_areas(&model.nodes, &model.elements, &lower_face);
for ((lower, upper), area) in lower_face.iter().zip(&upper_face).zip(&areas) {
    let pair = Pair::new(*lower, *upper, [0.0, 1.0, 0.0], *area, DEFAULT_STIFFNESS)
        .expect("a normal")
        .with_friction(0.2);
    model.pairs.push(pair);
}
model.fix(&bottom);
let top = model.couple_spread([10.0, 20.0, 10.0], &top_face);
let at = |component| Dof::Reference { coupling: top, component };

let steps = [
    Step::new().with(at(1), -10_000.0),
    Step::new().with(at(1), -10_000.0).with(at(0), 1_000.0),
];
let analysis = analyse(&model, &steps, &Options::default())?;
for step in &analysis.steps {
    let sliding = step.pairs.iter().filter(|pair| pair.state == ContactState::Slip).count();
    println!("{sliding} pairs slide, {} rounds", step.rounds);
}
```

Ein Modell ohne Kontakt und Balken rechnet `solve()` mit einer einzigen Faktorisierung.

## Dokumentation und Beispiele

- [docs/howto.de.md](docs/howto.de.md): Modell aufbauen, Kontaktpaare, Balken und Vorspannung, Lastschritte,
  Ergebnisse lesen, Fehler
- [docs/algorithm.md](docs/algorithm.md) (englisch): die Arbeitsweise des Kerns Schritt für Schritt, mit seinen
  Konstanten
- [examples/two_blocks.rs](examples/two_blocks.rs): `cargo run --release --example two_blocks` drückt und schert zwei
  Klötze und gibt Kontaktzustände und Kräfte jedes Schritts aus
- [CHANGELOG.md](CHANGELOG.md)

## Entwicklung

```bash
cargo test --release
cargo clippy --all-targets -- -D warnings
cargo fmt --check
```

`FEM_CONTACT_THREADS` legt die Zahl der Threads fest; mit `FEM_CONTACT_TRACE` meldet die Bibliothek jeden
Abschnitt und jede Kontaktrunde mit ihrer Dauer auf der Standardfehlerausgabe.

## Lizenz

Copyright (C) 2026 Thorsten Schnebeck.

`fem-contact` ist freie Software unter der GNU General Public License, Version 3 oder später
(`GPL-3.0-or-later`). Der vollständige Text steht in [COPYING](COPYING) und
[LICENSES/GPL-3.0-or-later.txt](LICENSES/GPL-3.0-or-later.txt). Es gibt keine Gewährleistung, soweit das Gesetz es
zulässt.
