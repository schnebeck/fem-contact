# fem-contact verwenden

Diese Anleitung baut ein Modell der Reihe nach auf: Netz und Werkstoff, Lager und Lasten, Kopplungen,
Kontaktpaare, Balken mit Vorspannung, Lastschritte und zum Schluss die Ergebnisse. Wie der Kern intern arbeitet,
beschreibt [algorithm.md](algorithm.md) (englisch).

## Abhängigkeit eintragen

Die Bibliothek liegt nicht auf crates.io, sondern wird über git eingebunden:

```toml
[dependencies]
fem-contact = { git = "https://github.com/schnebeck/fem-contact" }
```

Mit `rev = "..."` lässt sich ein Commit festhalten, damit der Build reproduzierbar bleibt. Alles, was über
Spielzeugmodelle hinausgeht, sollte im Release-Modus laufen; ohne Optimierung ist die Zerlegung der Matrix
langsam.

## Einheiten

Eigene Einheiten kennt die Bibliothek nicht. Jedes in sich stimmige System passt. Die Beispiele rechnen in N, mm
und N/mm² (MPa); Steifigkeiten je Fläche haben dann N/mm³, Biegesteifigkeiten von Balken N·mm².

## Netz und Werkstoff

Ein `Model` enthält Knoten und Zehn-Knoten-Tetraeder. Jedes Element nennt zuerst seine vier Ecken, danach die
Mittenknoten der Kanten 0-1, 1-2, 2-0, 0-3, 1-3 und 2-3 (`element::EDGES`). Die Ecken müssen ein positives Volumen
aufspannen.

```rust
use fem_contact::{quadratic, Elastic, Model};

let steel = Elastic { modulus: 210_000.0, poisson: 0.3 };
let (nodes, elements) = quadratic(&corners, &tets).expect("valid corner indices");
let mut model = Model::uniform(nodes, elements, steel);
```

`quadratic()` nimmt lineare Tetraeder, richtet sie positiv aus und ergänzt gemeinsame Mittenknoten. Bei mehreren
Werkstoffen füllt man `model.materials` und gibt jedem Element in `model.element_material` den Index seines
Werkstoffs.

Körper, die sich über Kontakt berühren, brauchen auf beiden Seiten der Fuge eigene Knoten. Am einfachsten
vernetzt man jeden Körper für sich, mit derselben Oberflächentriangulierung auf der gemeinsamen Fläche, und hängt
Knoten und Elemente des zweiten Körpers mit verschobenen Indizes an.

## Lager und Lasten

Lager sind vorgegebene Werte von Freiheitsgraden. `Dof::Node { node, axis }` bezeichnet die Verschiebung eines
Knotens in x, y oder z (Achse 0, 1, 2).

```rust
model.fix(&bottom);                 // all three directions held at zero
model.hold(&top, 1, -0.002);        // prescribed displacement along y
model.push(&edge, 0, 25.0);         // a force along x at every listed node
```

Modelllasten (`model.loads`) wirken in jedem Lastschritt. Das Modell darf sich nicht als starrer Körper bewegen
können: Es braucht mindestens sechs unabhängige Lager oder Kontakt und Reibung, die es halten. Ein nicht gehaltenes
Modell endet mit `Error::NotHeld` oder `Error::Residual`.

Soll ein Lager nicht in x, y oder z wirken, bekommt der Knoten in `model.frames` ein eigenes Achsensystem (die
Zeilen sind die Einheitsvektoren seiner Achsen) und wird über `Dof::Local { node, axis }` gelagert. Eine
Zylinderfläche, die sich radial dehnen darf, hält so die axiale und die Umfangsrichtung und lässt die radiale
frei.

## Kopplungen

Eine Kopplung bindet eine Knotenmenge an einen Bezugspunkt mit sechs Bewegungen, drei Verschiebungen und drei
Drehungen, ansprechbar als `Dof::Reference { coupling, component }`.

- `model.couple(point, &nodes)` koppelt starr: Die Knoten folgen dem Punkt wie ein starrer Körper. Ihre eigenen
  Freiheitsgrade entfallen, eigene Lager können sie daher nicht tragen.
- `model.couple_spread(point, &nodes)` koppelt verteilend: Der Punkt folgt der flächengewichteten mittleren
  Bewegung der Knoten, die ihre Freiheitsgrade behalten. So bringt man eine resultierende Kraft und ein Moment auf
  eine Fläche, ohne sie zu versteifen.

Eine starre Kopplung ohne Knoten ist ein freier Punkt im Raum, etwa das eingespannte Ende eines Balkens.

## Kontaktpaare

Ein `Pair` verbindet einen Knoten des unteren Körpers mit dem deckungsgleichen Knoten des oberen:

```rust
use fem_contact::{node_areas, Pair, DEFAULT_STIFFNESS};

let areas = node_areas(&model.nodes, &model.elements, &lower_face);
for ((lower, upper), area) in lower_face.iter().zip(&upper_face).zip(&areas) {
    let pair = Pair::new(*lower, *upper, normal, *area, DEFAULT_STIFFNESS)
        .expect("a normal with length")
        .with_friction(0.15);
    model.pairs.push(pair);
}
```

- **Normale:** Sie zeigt vom unteren in den oberen Körper, also in Richtung der äußeren Normalen der unteren
  Fläche. Ein positiver Spalt entlang der Normalen öffnet das Paar.
- **Fläche:** der Anteil der Fuge, für den das Paar steht. `node_areas()` berechnet ihn aus den Elementflächen,
  deren sechs Knoten alle in der Knotenmenge liegen: ein Zwölftel einer Fläche für einen Eckknoten, ein Viertel für
  einen Mittenknoten.
- **Steifigkeit:** die Federsteifigkeit je Fläche, normal und in der Tangentialebene. Ein geschlossenes Paar dringt
  um Pressung durch Steifigkeit ein. `DEFAULT_STIFFNESS` (2·10⁶ N/mm³) passt für Stahl in N und mm; für andere
  Werkstoffe skaliert man sie mit dem Elastizitätsmodul.
- **Reibung:** die Reibungszahl nach Coulomb; null für ein reibungsfreies Paar.
- **Blend:** Passen die Netze nicht zueinander, kann eine Seite des Paars ein Punkt auf einer Sechs-Knoten-Fläche
  sein. Dazu setzt man `pair.blend = Some(Blend { nodes, weights, upper })` mit den sechs Flächenknoten, den Werten
  ihrer Formfunktionen im Punkt und der Seite, die der Punkt ersetzt.

Jedes Paar beginnt geschlossen und haftend. Knoten eines Paars dürfen keine vorgegebene Verschiebung ungleich null
tragen; fest gehaltene Knoten sind erlaubt.

## Balken und Vorspannung

Ein `Beam` verläuft zwischen den Bezugspunkten zweier Kopplungen. Seine y-Achse zeigt vom Fuß zum Kopf, und sein
Querschnitt biegt sich in beiden Ebenen gleich:

```rust
use fem_contact::{Beam, Section};

let foot = model.couple_spread([0.0, 0.0, 0.0], &nut_face);
let head = model.couple_spread([0.0, 30.0, 0.0], &head_face);
model.beams.push(Beam {
    foot,
    head,
    section: Section::round(10.0, 30.0, steel),
    preload: Some(20_000.0),
});
```

`Section::round` liefert Längs-, Biege-, Schub- und Torsionssteifigkeit eines Rundstabs; für andere Querschnitte
füllt man `Section` selbst. Ein Balken mit Vorspannkraft wird vor den Lastschritten in einem eigenen Schritt
angezogen: Die Vorspannkraft zieht seine beiden Bezugspunkte zusammen, während der Balken längs seiner Achse frei
ist, und der Kontakt stellt sich ein. In den Lastschritten wirkt der Balken ganz und behält seine Vorspannung im
angezogenen Zustand. Eine Betriebslast ändert seine Längskraft daher um den Anteil, den ihm die Steifigkeiten
zuweisen.

## Lastschritte

Ein `Step` enthält die Lasten eines Schritts zusätzlich zu den Modelllasten. Gemeint sind jeweils die gesamten
Lasten des Schritts, kein Zuwachs:

```rust
use fem_contact::{analyse, Dof, Options, Step};

let at = |component| Dof::Reference { coupling: top, component };
let steps = [
    Step::new().with(at(1), -10_000.0),                         // press
    Step::new().with(at(1), -10_000.0).with(at(0), 3_000.0),    // press and shear
    Step::new().with(at(1), -10_000.0),                         // shear removed
];
let analysis = analyse(&model, &steps, &Options::default())?;
```

Kontaktzustand und Schlupf gehen von Schritt zu Schritt über: Ein Paar, das im zweiten Schritt geglitten ist,
behält seinen Schlupf im dritten und haftet von dort aus.

In `Options` stehen:

- `friction`: `Friction::Coulomb` (Reibungszahlen der Paare) oder `Friction::Sticking` (alle geschlossenen Paare
  haften),
- `fallback`: ob ein Gleitzustand, der sich in 40 Runden nicht einstellt, mit haftenden Paaren neu gerechnet wird
  (`analysis.sliding` ist dann `Sliding::Unsettled`) oder mit `Error::Contact` endet,
- `limits`: höchste Zahl an Unbekannten und Matrixeinträgen, zulässiges Residuum und erlaubte Rechenzeit,
- `stop`: ein `Stop`-Griff. `stop.stop()` aus einem anderen Thread beendet die Rechnung, `stop.progress()` nennt
  Abschnitt und Kontaktrunde.

## Ergebnisse lesen

`analysis.preload` enthält den Vorspannschritt, sofern es ihn gibt, `analysis.steps` die Lastschritte in ihrer
Reihenfolge. Ein `StepResult` bietet:

- `moves`: die Verschiebung jedes Knotens; `references`: die sechs Bewegungen jedes Bezugspunkts,
- `reactions`: die Reaktion an jedem Lager, in der Reihenfolge von `model.supports`,
- `pairs`: je Paar den Zustand `state` (`Open`, `Stick`, `Slip`), die Pressung `pressure`, den Schub `shear` in den
  beiden Tangentenrichtungen und den Spalt `gap` im Achsensystem des Paars. `PairResult::force()` macht daraus die
  Kraft auf den oberen Körper, `StepResult::contact_force()` summiert sie über eine Liste von Paaren,
- `beams`: die Endkräfte jedes Balkens in seinem Achsensystem. Die Plätze 0 bis 5 gehören zum Fuß, 6 bis 11 zum
  Kopf, jeweils drei Kräfte und drei Momente; Platz 7 ist die Längskraft, positiv bei Zug,
- `rounds` und `undecided`: die Kontaktrunden des Schritts und die Paare am Rand der Kontaktzone, die immer wieder
  wechselten und offen gelassen wurden.

Schnittgrößen im Inneren eines Körpers ergeben sich am freigeschnittenen Teil: Man nimmt die Elemente auf einer
Seite des Schnitts und die Knoten im Schnitt, und `section_forces(&model, &step.moves, &elements, &cut, point)`
liefert Kraft und Moment um `point`, die der übrige Körper darauf ausübt. `element_forces()` gibt die Knotenkräfte
eines einzelnen Elements.

Die Pressung einzelner Paare wechselt zwischen Eck- und Mittenknoten der quadratischen Flächen. Vor dem Vergleich
mit einem Nennwert summiert man daher Kräfte über die Fuge oder mittelt die Pressung über eine Fläche.

## Fehler

Jede Ablehnung ist ein `Error` mit einem festen Namen `name()`:

| Fehler | Bedeutung |
| --- | --- |
| `Model` | ein fehlender Index, ein nicht endlicher Wert, ein Knoten in zwei starren Kopplungen, ein Lager an einem gekoppelten Knoten, ein Paar oder Balken an einem bewegten Lager, oder Balken und Paare in `solve()` |
| `Material` | ein Elastizitätsmodul, der nicht positiv ist, oder eine Querkontraktionszahl außerhalb von 0 bis 0,5 |
| `Inverted` | ein Element ohne positives Volumen |
| `SystemLimit` | mehr Unbekannte oder Matrixeinträge, als die Grenzen erlauben |
| `NotHeld` | die Matrix ist singulär: ein Teil kann sich frei bewegen |
| `Residual` | die Lösung verfehlt die Gleichungen um mehr als die Grenze |
| `Contact` | der Kontaktzustand hat sich in 40 Runden nicht eingestellt |
| `Stopped`, `Duration` | der Aufrufer hat die Rechnung beendet, oder die Zeit ist abgelaufen |

## Lastschritte selbst führen

`analyse` genügt, solange jeder Schritt aus Lasten an Freiheitsgraden besteht. Ein Programm mit eigenen
Lastschritten (eine zweite Lösung, die den Kontaktzustand der ersten übernimmt, eigene Matrizen zwischen
Referenzpunkten, Kräfte, die von der Lösung abhängen) arbeitet direkt mit den Stufen aus `fem_contact::kernel`; die
Doku des Moduls zählt sie der Reihe nach auf. Zwei Haken lassen dem Programm die Kontrolle über die Runden:

- `Contact::settle_with` nimmt einen `Rounds`-Wert entgegen. Dessen `forces` fügt vor jeder Runde eigene Kräfte
  hinzu, `judge` bekommt das Ergebnis der Runde zu sehen (Wechsel, offene Paare, Spannungen) und entscheidet, ob
  der Schritt weiterläuft. `Settled::early` zeigt an, dass das Programm den Schritt beendet hat, bevor sich die
  Paare eingestellt hatten.
- `Pair::with_group` gibt einem Paar die Nummer seiner Kontaktfläche, damit sich Ergebnisse je Fläche aufsummieren
  lassen.

`kernel::set_threads` legt die Größe des Thread-Pools vor seinem ersten Einsatz fest und ersetzt dann
`FEM_CONTACT_THREADS`.

## CalculiX-Decks

Das Modul `fem_contact::ccx` liest den CalculiX-Ausschnitt, den auch `fem-solve` versteht (die README zählt ihn
auf), und schreibt die Ergebnisdateien. Das Programm selbst ist nur eine dünne Hülle darum.

```rust
use fem_contact::ccx::{dat, frd, read, run, vtu, ReadOptions};

let text = std::fs::read_to_string("job.inp")?;
let deck = read(&text, &ReadOptions::default())?;      // DeckError names the line
for note in &deck.notes {
    println!("note: {note}");                          // keywords read without effect
}
let outcomes = run(&deck, &fem_contact::Limits::default())?;
std::fs::write("job.frd", frd(&deck, &outcomes))?;
std::fs::write("job.dat", dat(&deck, &outcomes))?;
std::fs::write("job.vtu", vtu(&deck, &outcomes))?;
```

Ein `Deck` enthält die Knoten mit ihren Nummern aus dem Deck, die C3D10-Elemente, je Element einen Werkstoff und
die Schritte mit Lagern, Lasten und Ausgabewünschen. `run` liefert je Schritt ein `Outcome` mit der Schrittzeit,
den Verschiebungen und den Knotenkräften aller Knoten in der Reihenfolge von `deck.nodes`. Man kann ein Deck auch
nur einlesen und daraus ein eigenes `Model` bauen, etwa um zwischen den Teilen des Decks Kontaktpaare zu setzen.

`ReadOptions::linear_as_quadratic` macht aus C3D4-Elementen C3D10 mit Seitenmittenknoten auf den geraden Kanten;
die zusätzlichen Knoten werden ab der größten Knotennummer des Decks weitergezählt.

## Hinweise

- Ein neues Modell prüft man am besten zuerst mit `Friction::Sticking`. Das stellt sich in wenigen Runden ein und
  zeigt, ob Lager und Lasten stimmen.
- Ein Körper, den nur reibungsfreier Kontakt hält, ruht auf der kleinen Steifigkeit, die gleitende Paare behalten.
  Lager, die seine Starrkörperbewegung in der Ebene unterbinden, schaden nicht, wenn sie ohnehin keine Last tragen.
- Mit `FEM_CONTACT_TRACE=1` erscheint jede Runde mit der Zahl der wechselnden Paare und der Reibungsausnutzung der
  geschlossenen Paare.
