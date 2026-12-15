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
  einmal berechnet; jede Kontaktrunde ist danach eine reine numerische Faktorisierung. Große Systeme ordnet
  eine eigene mehrstufige Nested Dissection; bei einer Million Unbekannten sinkt der Aufwand einer Zerlegung auf
  ein Fünftel.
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
- **Kein Vernetzer.** Das Netz bringt der Aufrufer mit, etwa aus tet-mesher oder als CalculiX-Deck für
  `fem-solve`; die Bibliothek selbst nimmt und liefert gewöhnliche Rust-Werte.

## Ausprobieren, ohne Code zu schreiben

Wer erst sehen will, was die Bibliothek rechnet, braucht keine Zeile Rust. Das Programm `fem-solve` liest ein
Eingabedeck im Format von CalculiX, rechnet es mit `fem-contact` und schreibt dieselben Ergebnisdateien, die
CalculiX schreiben würde. Das Modell darf also aus jedem Präprozessor stammen, der CalculiX-Decks ausgibt; die
Ergebnisse öffnet CalculiX GraphiX (cgx), ParaView liest die VTU-Datei oder, über ccx2paraview, die .frd-Datei.

```bash
cargo install --git https://github.com/schnebeck/fem-contact --bin fem-solve
fem-solve examples/cantilever.inp --vtu
```

Im geklonten Repository genügt `cargo run --release --bin fem-solve -- examples/cantilever.inp --vtu`. Neben dem
Deck liegen danach:

- `cantilever.frd` mit Knoten, Elementen und den Verschiebungen jedes Schritts im ASCII-Format von CalculiX,
  anzusehen mit `cgx -v cantilever.frd`,
- `cantilever.dat` mit den Tabellen, die das Deck mit `*NODE PRINT` anfordert: Verschiebungen (U), Knotenkräfte
  (RF) und deren Summen (TOTALS), gesetzt wie in der .dat-Datei von CalculiX,
- `cantilever.vtu`, nur mit `--vtu`: Netz, Werkstoffnummern und je Schritt ein Verschiebungsfeld als VTK-XML-Datei.

Zwei Decks liegen bei. [examples/cantilever.inp](examples/cantilever.inp) ist ein mit tet-mesher vernetzter
Kragbalken, an einem Ende gehalten und in drei Schritten belastet: Querlast, eine neue Last mit `OP=NEW`, dann eine
vorgegebene Verschiebung. [examples/layers.inp](examples/layers.inp) ist ein Block aus zwei Werkstoffen mit
`GENERATE`-Mengen und einer Menge aus Mengen.

**Vergleich mit CalculiX.** Beide Decks hat CalculiX 2.20 gerechnet. Der Test `tests/ccx.rs` legt jede Zahl jeder
Tabelle aus dessen .dat-Dateien neben die Zahl von `fem-solve`. Bezogen auf den größten Wert der jeweiligen
Tabelle weichen sie beim Kragbalken höchstens um 1,0·10⁻¹⁰ ab, beim Block um 2,3·10⁻¹⁵; beides liegt weit innerhalb
der Rundung der sieben gedruckten Stellen. `scripts/compare-ccx.sh` holt CalculiX in einen Wegwerf-Container mit
Debian, rechnet die Decks neu und wiederholt den Vergleich.

**Was gelesen wird.** Der Leser versteht genau den Teil des CalculiX-Formats, den die Bibliothek ohne Annäherung
rechnen kann. Bei jedem anderen Schlüsselwort bricht er mit dessen Namen und Zeile ab, denn stilles Übergehen könnte
das Ergebnis verfälschen.

| Schlüsselwort | Bedeutung |
|---|---|
| `*NODE` | Knotennummer und Koordinaten, wahlweise `NSET=` |
| `*ELEMENT` | `TYPE=C3D10`, wahlweise `ELSET=`; `C3D4` nur mit `--c3d4-as-c3d10` (siehe unten) |
| `*NSET`, `*ELSET` | Nummern und Namen anderer Mengen, `GENERATE`; `NALL` und `EALL` gibt es ohne Definition |
| `*MATERIAL`, `*ELASTIC` | isotrop: eine Zeile mit Elastizitätsmodul und Querkontraktionszahl |
| `*SOLID SECTION` | `ELSET=` und `MATERIAL=`; jedes Element braucht eine |
| `*BOUNDARY` | `Knoten oder Menge, erster FG[, letzter FG[, Wert]]`, Freiheitsgrade 1 bis 3, `OP=MOD` oder `OP=NEW`; vor dem ersten Schritt gilt sie in allen Schritten |
| `*CLOAD` | `Knoten oder Menge, FG, Wert` innerhalb eines Schritts, `OP=MOD` oder `OP=NEW` |
| `*STEP`, `*STATIC`, `*END STEP` | beliebig viele lineare statische Schritte; Zeitinkremente ändern an einem linearen Schritt nichts |
| `*NODE PRINT` | `NSET=`, `TOTALS=YES/ONLY`, Größen `U` und `RF`; die Anforderungen gelten weiter, bis ein Schritt eigene stellt |
| `*HEADING`, `*DENSITY`, `*EXPANSION`, `*NODE FILE`, `*EL FILE`, `*EL PRINT`, Ausgabeanforderungen | gelesen, ohne Wirkung; das Programm meldet sie |

Abgelehnt werden unter anderem Kontakt (`*CONTACT PAIR`, `*SURFACE INTERACTION`, `*SURFACE BEHAVIOR`, `*FRICTION`,
`*SURFACE`, Gap-Elemente), `*EQUATION`, `*SPRING`, Kopplungen und Starrkörper, Flächen- und Temperaturlasten,
`*AMPLITUDE`, `*TRANSFORM`, `*INCLUDE`, `NLGEOM`, nichtlineare Werkstoffe und alle Prozeduren außer `*STATIC`.

**Grenzen des Programms.**

- Kontakt rechnet nur die Bibliothek. Der Kontakt von CalculiX (Knoten auf Fläche, Fläche auf Fläche,
  Gap-Elemente) beruht auf einem anderen Modell als die Knotenpaare von fem-contact. Ein Deck mit Kontakt wird
  deshalb abgelehnt, statt mit einem fremden Modell gerechnet zu werden.
- Die .frd-Datei enthält nur Verschiebungen, keine Spannungen und Dehnungen.
- `--c3d4-as-c3d10` setzt jedem linearen Tetraeder Seitenmittenknoten auf die geraden Kanten. Gerechnet wird dann
  mit quadratischen Elementen; das liegt meist näher an der genauen Lösung, ist aber nicht das, was CalculiX für
  C3D4 ausgibt.
- Jeder Schritt wird für sich aus dem unbelasteten Zustand gerechnet, mit den Lagern und Lasten, die in ihm gelten.
  Bei linearen statischen Schritten macht CalculiX es ebenso.
- RF ist wie bei CalculiX die Summe der Elementkräfte am Knoten: an einem gehaltenen Freiheitsgrad die Reaktion, an
  einem freien die aufgebrachte Last.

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

## Grafikkarte und einfache Genauigkeit

Bei großen Systemen ab etwa einer Million Unbekannten kostet die numerische Zerlegung die meiste Zeit. Mit dem
Feature `accel`, das standardmäßig aktiv ist, sucht die Bibliothek beim Start nach den HIP-Bibliotheken einer
AMD-Karte (ROCm unter Linux, HIP SDK unter Windows) oder nach CUDA, cuBLAS und cuSOLVER einer NVIDIA-Karte. Sie
schaut im Suchpfad des Systems und unter `HIP_PATH`, `ROCM_PATH`, `CUDA_PATH` oder `CUDA_HOME` nach, unter Linux
zusätzlich in `/opt/rocm/lib`, `/usr/local/cuda/lib64` und `/opt/cuda/lib64`. Die Karte braucht die Bibliotheken von
ROCm oder dem CUDA-Toolkit; der Grafiktreiber allein genügt nicht. Zum Bauen und
Ausführen muss nichts davon installiert sein; ohne Karte rechnet sie wie gewohnt auf dem Prozessor.

Findet sie eine Karte, rechnet diese die großen Blöcke der Zerlegung in einfacher Genauigkeit. Ein CG-Verfahren auf
der Matrix in doppelter Genauigkeit bringt danach jede Lösung wieder auf volle Genauigkeit. Dieselbe Nachrechnung
erlaubt es, diese Blöcke auch auf dem Prozessor in einfacher Genauigkeit zu rechnen; das lohnt sich auf Rechnern
mit wenigen Kernen.

| Threads | Prozessor (faer) | Prozessor, einfache Genauigkeit | Grafikkarte |
| --- | --- | --- | --- |
| 2 | 797 s | 532 s | 311 s |
| 4 | 450 s | 348 s | 310 s |
| 8 | 286 s | 278 s | 316 s |

Gemessen wurde eine ganze Kontaktrechnung eines verschraubten Flanschs mit 1,05 Millionen Unbekannten und 14
Runden auf einem Ryzen mit acht Kernen und einer Radeon AI PRO R9700, nachgerechnet bis zu einem Rest von 1e-12.
Alle Ergebnisse stimmen in allen ausgegebenen Stellen überein. Mit vielen schnellen Kernen lohnen weder einfache
Genauigkeit noch Karte: Die Nachrechnung kostet dann etwa so viel, wie die schnellere Zerlegung spart.

`accel::set_card` und `accel::set_processor_single` schalten beides zur Laufzeit. `FEM_CONTACT_ACCEL` wählt die
Suche (`auto`, `hip`, `cuda`, `cpu` für die eigene Zerlegung ohne Karte, `off`); `FEM_CONTACT_CARD=0` und
`FEM_CONTACT_PROCESSOR_SINGLE=1` setzen die Anfangswerte der Schalter.

Warum eine Karte genommen wurde oder nicht, zeigt `accel::search_record`: jede versuchte Bibliothek mit der
Antwort des Laders, die Versionen von Treiber und Laufzeit, fehlgeschlagene Aufrufe mit ihrem Status sowie Name und
Speicher der Karte. Ein Programm kann diese Zeilen in einen Fehlerbericht übernehmen; mit `FEM_CONTACT_TRACE`
erscheinen sie schon während der Suche.

## Dokumentation und Beispiele

- [docs/howto.de.md](docs/howto.de.md): Modell aufbauen, Kontaktpaare, Balken und Vorspannung, Lastschritte,
  Ergebnisse lesen, Fehler
- [docs/algorithm.md](docs/algorithm.md) (englisch): die Arbeitsweise des Kerns Schritt für Schritt, mit seinen
  Konstanten
- [examples/two_blocks.rs](examples/two_blocks.rs): `cargo run --release --example two_blocks` drückt und schert zwei
  Klötze und gibt Kontaktzustände und Kräfte jedes Schritts aus
- [examples/cantilever.inp](examples/cantilever.inp), [examples/layers.inp](examples/layers.inp): CalculiX-Decks
  für `fem-solve`
- [scripts/compare-ccx.sh](scripts/compare-ccx.sh): wiederholt den Vergleich mit CalculiX in einem Container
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
