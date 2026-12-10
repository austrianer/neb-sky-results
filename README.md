# Mikromatrix: NEB-Mining und Himmelssuche nach Exoplaneten

*Offenes Datenpaket der kbonus-Suche, Bereich 20000–24999. Stand: 10. Dezember 2026.*

> **⚠️ Wichtiger Hinweis**
>
> **In diesem Paket ist kein bestätigter Planet.** Alle 29 Einträge sind **ungeprüfte Kandidaten und keine Entdeckungen**.
> Als Gruppe liegen sie auf Rauschniveau: Die echte Suche liefert 29 Überlebende, die Kontrollgruppe mit umgekehrtem
> Lichtfluss 32. Das stärkste Signal, KIC 4663466, ist wahrscheinlich ein **Bedeckungsveränderlicher**
> (zwei Sterne, die sich gegenseitig bedecken) oder ein **Blend** (Licht eines Nachbarsterns).

## Das Projekt

**Mikromatrix** verbindet zwei Dinge auf einem einzigen Heim-PC:

1. **NEB-Mining** (Neural Engine Byte).
2. **Himmelssuche (kbonus):** Wir durchsuchen Lichtkurven von Hintergrundsternen aus dem Kepler-Feld nach
   periodischen Helligkeitseinbrüchen. Solche Einbrüche entstehen, wenn ein Planet (oder ein zweiter Stern) vor
   seinem Stern vorbeizieht: ein *Transit*.

Dieses Paket enthält die Ergebnisse und die Prüfmethodik für den ersten vollständig geprüften Suchbereich,
**20000–24999** (Ränge in einer festen, zufälligen Reihenfolge der Hintergrund-M-Zwerge).

## Datenquelle

* **Kepler Bonus, KBONUS-BKG** ([MAST HLSP](https://archive.stsci.edu/hlsp/kbonus-bkg);
  Martínez-Palomera et al. 2023, [AJ 166, 238](https://iopscience.iop.org/article/10.3847/1538-3881/ad0727)).
  Das sind PSF-Lichtkurven von Sternen, die im Hintergrund der Kepler-Pixelaufnahmen liegen. Als Eingangskatalog dient Gaia DR3.
  Gesucht wird in der Teilmenge der **Hintergrund-M-Zwerge** (`mstars`-Katalog).
* Verglichene Kataloge:
  * [NASA Exoplanet Archive: KOI Cumulative Table](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=cumulative)
    (Kepler Objects of Interest, inklusive CONFIRMED und FALSE POSITIVE)
  * [NASA Exoplanet Archive: Kepler DR25 TCE Table](https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=q1_q17_dr25_tce)
    (Threshold Crossing Events)
  * [Kepler Eclipsing Binary Catalog, Kirk et al. 2016](https://keplerebs.villanova.edu/)
    ([VizieR J/AJ/151/68](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/151/68))
  * [Gaia DR3](https://gea.esac.esa.int/archive/) (Sternparameter und Nachbarsterne)

## Methode

### 1. Suche (`methodology/hunt.py`)

* Für jeden Stern wird die Lichtkurve bereinigt: Kepler-Qualitätsmaske 175, und jeder Quarter wird mit einem
  gleitenden Median über 2 Tage normiert. Danach läuft eine **Box-Least-Squares-Suche (BLS)**
  (`astropy.timeseries.BoxLeastSquares`) über Perioden von 0,7 bis 20 Tagen. Das bekannte Artefaktband
  12,5–14,5 Tage wird ausgelassen.
* **Pipeline-ähnliche Prüfungen** (`vet.py`) in der Reihenfolge der Kepler-Pipeline:
  * MES ≥ 7,1 (Kepler-Nachweisschwelle)
  * mindestens 3 Transits
  * kein einzelnes Ereignis dominiert
  * mindestens 60 % der Ereignisse sind Einbrüche
  * ungerade und gerade Transits haben ähnliche Tiefe
  * kein Sekundäreclipse
  * die Dauer passt zu einem M-Zwerg
  * die Tiefe ändert sich nicht stark zwischen den Kepler-Saisons
  * die Form passt zu einem Planeten
* Ein kleines neuronales Modell bewertet die gefaltete Lichtkurve (**Modell-Score**).
* **Überlebender (Survivor)** = alle Prüfungen bestanden **und** Modell-Score ≥ 4.

### 2. Kontrollgruppe mit umgekehrtem Lichtfluss

Jeder Stern wird ein zweites Mal durchsucht, diesmal mit **umgekehrtem Lichtfluss** (Vorzeichen des Flusses
gedreht). Ein Planet kann nur Einbrüche erzeugen, keine Aufhellungen. Was die umgekehrte Suche durchlässt, ist
deshalb Rauschen oder Systematik. **Liegen echte Überlebende und Kontroll-Überlebende gleichauf, ist die Ausbeute
mit Rauschen verträglich.**

### 3. Prüfung der Kandidaten (`methodology/vet_range.py`)

Das Skript prüft jeden fertigen Bereich automatisch und nur lesend:

* **Katalogabgleich:** KOI Cumulative (inkl. Fehlalarme), DR25 TCE und der Kepler EB Catalog (Kirk+2016).
  Gesucht wird innerhalb von 600″ nach derselben Periode oder einer einfachen Harmonischen (1, 2, ½, 3, ⅓, 3/2, 2/3).
* **Gemeinsame Periode:** Wie viele andere Sterne im Bereich haben dieselbe Periode (innerhalb 0,05 %), und wie
  viele wären zufällig zu erwarten? Haben sie zusätzlich **dieselbe Phase** (gleiche Transitzeiten), spricht das
  für eine instrumentelle **Systematik**.
* **Gaia DR3:** Parallaxe, G und BP−RP liefern einen groben Sternradius für M-Zwerge (Tabelle von Pecaut & Mamajek 2013).
  Daraus ergibt sich der geschätzte Radius des Begleiters aus der Tiefe. Außerdem werden Nachbarsterne innerhalb
  von 8″ geprüft (ein Kepler-Pixel hat 4″).
* **Lichtkurven-Diagnostik** (separate Nachprüfung, Spalten `lc_*`, `centroid_*`, `empirical_fap`):
  * **Ungerade/gerade:** Unterscheiden sich die Tiefen der ungeraden und geraden Transits? Wenn ja, deutet das
    auf einen Bedeckungsveränderlichen mit doppelter Periode hin.
  * **Sekundärsignal** bei Phase 0,5: Ein zweiter Einbruch dort spricht für einen Bedeckungsveränderlichen.
  * **Zentroid:** Wandert der Lichtschwerpunkt während des Transits? Wenn ja, kommt das Signal von einem Nachbarstern.
  * **Tiefe pro Saison / pro Ereignis:** Schwankt die Tiefe, spricht das für einen Blend oder eine Systematik.
  * **Empirische Fehlalarm-Wahrscheinlichkeit:** Das Signal wird mit 300 zufälligen Phasen verglichen.
* Für jeden Kandidaten gibt es ein **Urteil** und eine Begründung, dazu eine Tabelle möglicher Filterregeln
  (echt gegen Kontrolle).

## Ergebnisse: Bereich 20000–24999

* Durchsuchte Sterne: **3894** (4994 Zeilen, davon 1100 mit zu wenigen Datenpunkten)
* Überlebende: **29 echt gegen 32 Kontrolle** → **Rauschniveau**
* Urteile der automatischen Prüfung (mit Katalogabgleich):

| Urteil | Anzahl |
|---|---|
| Spur – genauer ansehen | 6 |
| schwache / zweifelhafte Spur | 18 |
| Systematik (gleiche Periode und Phase in anderen Sternen) | 3 |
| bekannter KOI-Fehlalarm in der Nähe (Kontamination) | 1 |
| bedeckungsveränderlich-artig (zu tief / zu groß) | 1 |

Die 6 „Spuren“ sind **keine Planetenkandidaten im wissenschaftlichen Sinn**. Sie haben nur die automatischen
Prüfungen bestanden. Vier der sechs (KIC 11442340, KIC 2697248, KIC 9490175, KIC 10191939) beruhen auf Lichtkurven ohne PSF-Fluss (nur
Aperturfluss), und dort ist Kontamination durch Nachbarsterne wahrscheinlicher. KIC 8233923 hat einen deutlich
helleren Gaia-Nachbarn (G = 14,1) in 5,3″ Abstand. KIC 9490175 hat ein
Sekundärsignal von −2,6 sigma und fällt durch den neuen Filter.

### Stärkstes Signal: KIC 4663466

| | |
|---|---|
| Stern | [KIC 4663466](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=4663466) (Gaia DR3 2052442893689539456) |
| Periode | 6,3512 Tage |
| Tiefe | ≈ 2,4–2,5 % (hunt: 23803 ppm; Lichtkurven-Nachprüfung: 24995 ± 1402 ppm) |
| MES / Modell-Score | 14,6 / 15 |
| Transits | 13 |
| Ungerade/gerade | 0,7 sigma (kein Unterschied) |
| Sekundärsignal | 1,1 sigma (hunt) bzw. 1534 ± 1382 ppm (Nachprüfung): nicht signifikant |
| Zentroid | keine signifikante Verschiebung (0,1 / 1,0 sigma) |
| Geschätzter Begleiterradius | ≈ 7–11 Erdradien (je nach Sternradius) → etwa Jupitergröße oder größer |
| Kataloge | kein Treffer in KOI, DR25 TCE oder Kepler EB Catalog |
| Auffällig | Die Periode teilen 4 Sterne im Bereich (1,4 wären zufällig erwartet) |
| Urteil | schwache / zweifelhafte Spur. **Wahrscheinlich ein Bedeckungsveränderlicher oder Blend, kein Planet.** |

![Faltung von KIC 4663466](plots/fold-kic-004663466.png)

Das Signal ist real und periodisch, mit 13 sauberen Einbrüchen. Die Tiefe von 2,5 % ist für einen Planeten um
einen M-Zwerg aber sehr groß. Realistisch wäre das nach weiteren Prüfungen eine Meldung als neuer
Bedeckungsveränderlicher, keine Planetenentdeckung.

### Alle 29 Kandidaten

| Stern | P (Tage) | Tiefe (ppm) | MES | Score | Urteil | Filter v2 | Faltung |
|---|---|---|---|---|---|---|---|
| [KIC 4663466](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=4663466) | 6.3512 | 23803 | 14.6 | 15 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-004663466.png) |
| [KIC 11442340](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=11442340) | 6.6372 | 3736 | 7.3 | 15 | Spur – genauer ansehen | behalten | [plot](plots/fold-kic-011442340.png) |
| [KIC 2697248](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=2697248) | 5.9100 | 2112 | 7.5 | 12 | Spur – genauer ansehen | behalten | [plot](plots/fold-kic-002697248.png) |
| [KIC 9490175](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=9490175) | 10.4521 | 4724 | 7.7 | 11 | Spur – genauer ansehen | entfernt: Sekundärsignal | [plot](plots/fold-kic-009490175.png) |
| [KIC 5707757](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=5707757) | 19.2364 | 4478 | 7.6 | 11 | Systematik (gleiche Periode und Phase) | entfernt: phasengleiche Periode | [plot](plots/fold-kic-005707757.png) |
| [KIC 8233923](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=8233923) | 16.5450 | 270 | 7.1 | 11 | Spur – genauer ansehen | behalten | [plot](plots/fold-kic-008233923.png) |
| [Gaia DR3 2131620310846528384](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3&Source=2131620310846528384) | 7.7209 | 426 | 8.0 | 10 | Spur – genauer ansehen | behalten | [plot](plots/fold-gaia-dr3-2131620310846528384.png) |
| [KIC 9080733](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=9080733) | 5.7422 | 277 | 7.3 | 10 | Systematik (gleiche Periode und Phase) | entfernt: phasengleiche Periode | [plot](plots/fold-kic-009080733.png) |
| [KIC 10191939](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=10191939) | 9.3776 | 6009 | 7.1 | 10 | Spur – genauer ansehen | behalten | [plot](plots/fold-kic-010191939.png) |
| [Gaia DR3 2105287587184189184](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=I/355/gaiadr3&Source=2105287587184189184) | 6.4596 | 8202 | 7.9 | 9 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-gaia-dr3-2105287587184189184.png) |
| [KIC 8826805](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=8826805) | 19.2865 | 5404 | 7.7 | 9 | Systematik (gleiche Periode und Phase) | entfernt: phasengleiche Periode | [plot](plots/fold-kic-008826805.png) |
| [KIC 10070152](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=10070152) | 6.7491 | 1679 | 7.3 | 9 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-kic-010070152.png) |
| [KIC 4769099](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=4769099) | 12.0879 | 21339 | 7.1 | 9 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-kic-004769099.png) |
| [KIC 4741807](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=4741807) | 19.5022 | 6319 | 7.1 | 9 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-004741807.png) |
| [KIC 3630287](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=3630287) | 9.9150 | 897 | 7.2 | 8 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-kic-003630287.png) |
| [KIC 3337302](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=3337302) | 7.0473 | 14884 | 7.1 | 8 | bekannter KOI-Fehlalarm in der Nähe | entfernt: bekanntes Signal in der Nähe | [plot](plots/fold-kic-003337302.png) |
| [KIC 12168881](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=12168881) | 17.8008 | 6690 | 8.0 | 7 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-012168881.png) |
| [KIC 4571371](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=4571371) | 12.0705 | 2376 | 7.3 | 7 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-004571371.png) |
| [KIC 6225742](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=6225742) | 10.5045 | 8063 | 7.1 | 7 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-006225742.png) |
| [KIC 4371925](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=4371925) | 16.3255 | 16791 | 7.7 | 6 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-kic-004371925.png) |
| [KIC 9157310](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=9157310) | 17.5260 | 59619 | 20.0 | 5 | bedeckungsveränderlich-artig (zu tief) | entfernt: zu tief | [plot](plots/fold-kic-009157310.png) |
| [KIC 11137169](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=11137169) | 9.5113 | 1848 | 8.1 | 5 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-kic-011137169.png) |
| [KIC 5281564](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=5281564) | 18.0164 | 4842 | 7.4 | 5 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-005281564.png) |
| [KIC 12267933](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=12267933) | 17.0953 | 12253 | 7.3 | 5 | schwache / zweifelhafte Spur | entfernt: Sekundärsignal | [plot](plots/fold-kic-012267933.png) |
| [KIC 7774103](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=7774103) | 15.0131 | 4371 | 7.7 | 4 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-007774103.png) |
| [KIC 6780649](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=6780649) | 16.8975 | 5603 | 7.6 | 4 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-006780649.png) |
| [KIC 3757969](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=3757969) | 16.7870 | 913 | 7.3 | 4 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-003757969.png) |
| [KIC 10354548](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=10354548) | 16.3372 | 2696 | 7.2 | 4 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-010354548.png) |
| [KIC 10480694](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/133/kic&KIC=10480694) | 7.7456 | 1223 | 7.2 | 4 | schwache / zweifelhafte Spur | behalten | [plot](plots/fold-kic-010480694.png) |

Alle Kennzahlen und Begründungen stehen in [`data/candidates-20000-24999.csv`](data/candidates-20000-24999.csv).

## Der schärfere Filter (Filter v2)

`vet_range.py` testet mögliche Zusatzregeln darauf, ob sie Kontroll-Überlebende schneller entfernen als echte.
Eine Regel hilft nur, wenn das Verhältnis echt/Kontrolle steigt.

| Regel | echt | Kontrolle | echt/Kontrolle |
|---|---|---|---|
| Ausgangsbasis (hunt.py: PASS + Score ≥ 4) | 29 | 32 | 0.91 |
| phasengleiche gemeinsame Periode entfernen | 26 | 32 | 0.81 |
| jede gemeinsame Periode entfernen (N ≥ 1) | 5 | 3 | 1.67 |
| gemeinsame Periode N ≥ 2 entfernen | 10 | 7 | 1.43 |
| gemeinsame Periode N ≥ 3 entfernen | 19 | 14 | 1.36 |
| Tiefe ≤ 30000 ppm | 28 | 31 | 0.90 |
| Tiefe ≤ 10000 ppm | 23 | 20 | 1.15 |
| MES ≥ 7.5 | 13 | 22 | 0.59 |
| MES ≥ 8 | 5 | 9 | 0.56 |
| MES ≥ 9 | 2 | 3 | 0.67 |
| ungerade/gerade < 1.5 sigma | 24 | 24 | 1.00 |
| \|Sekundärsignal\| < 2 sigma | 21 | 28 | 0.75 |
| Saisonverhältnis < 3 (oder n/a) | 18 | 18 | 1.00 |
| Score ≥ 8 | 16 | 19 | 0.84 |
| Score ≥ 10 | 9 | 10 | 0.90 |
| Anzahl Transits ≥ 20 | 26 | 23 | 1.13 |
| Kombination A: keine phasengleiche Häufung + Tiefe ≤ 30000 + \|Sekundär\| < 2 + ungerade/gerade < 1.5 | 15 | 20 | 0.75 |
| Kombination B: A + MES ≥ 8 | 3 | 5 | 0.60 |
| Kombination C: A + Saisonverhältnis < 3 + Score ≥ 8 | 7 | 7 | 1.00 |
| Kombination D: MES ≥ 9 + Tiefe ≤ 30000 | 1 | 3 | 0.33 |
| Kombination E: MES ≥ 7.5 + \|Sekundär\| < 2 | 9 | 18 | 0.50 |
| Kombination F: E + keine phasengleiche Häufung + Tiefe ≤ 30000 | 6 | 17 | 0.35 |
| Kombination G: F + Saisonverhältnis < 3 | 4 | 10 | 0.40 |

Bei so kleinen Zahlen sind Unterschiede von wenigen Überlebenden **nicht signifikant**.

**Umgesetzt wurde Filter v2** als Nachfilter am Ende jedes Bereichs (`postfilter()` in `hunt.py`). Er gilt für die
echte Suche und die Kontrolle gleichermaßen und entfernt einen Überlebenden, wenn:

1. die **Tiefe > 30000 ppm** ist (tiefer als 3 % kann bei einem M-Zwerg kein Planet sein: Bedeckungsveränderlicher oder Blend),
2. das **Sekundärsignal bei Phase 0,5 ≥ 2 sigma** ist (Hinweis auf einen Bedeckungsveränderlichen),
3. ein anderer Stern im Bereich **dieselbe Periode (0,05 %) und dieselbe Phase** hat (instrumentelle Systematik),
4. innerhalb von 600″ ein **bekanntes Kepler-Signal** (KOI, DR25 TCE oder Kepler EB Catalog) mit derselben Periode
   oder einer einfachen Harmonischen liegt.

Auf denselben Bereich erneut angewandt, bleiben **16 echte gegen 26 Kontroll-Überlebende**. Entfernt wurden
13 echte (8 Sekundärsignal, 3 phasengleiche Periode, 1 zu tief, 1 bekanntes Signal in der Nähe) und 6 Kontroll-Überlebende.
Der Filter räumt also bekannte Fehlalarme, Bedeckungsveränderliche und Systematiken weg. Die Ausbeute bleibt aber
**auf Rauschniveau**, weil die Kontrolle weiterhin größer ist als die echte Zahl.

## Inhalt und Datenformat

```
neb-sky-results/
├── README.md                          diese Beschreibung
├── LICENSE                            Lizenzübersicht
├── LICENSE-CC-BY-4.0.txt              Daten und Plots: CC BY 4.0
├── LICENSE-MIT.txt                    Code: MIT
├── data/
│   ├── candidates-20000-24999.csv     29 Kandidaten mit Kennzahlen, Urteilen und Filter-v2-Status
│   └── control-comparison.csv         Filterregeln: echte gegen Kontroll-Überlebende
├── methodology/
│   ├── vet_range.py                   automatische Prüfung eines fertigen Bereichs
│   ├── hunt.py                        BLS-Suche + Prüfungen + Kontrollgruppe + Filter v2
│   ├── kb_common.py                   Hilfsfunktionen für hunt.py (Download, Lichtkurven, Modell)
│   └── vet.py                         Hilfsfunktionen für hunt.py (BLS, Pipeline-Prüfungen)
└── plots/
    └── fold-<quelle>.png              Faltungsplots aller 29 Kandidaten
```

### `data/candidates-20000-24999.csv`

Eine Zeile pro Kandidat, sortiert wie im Prüfbericht (Score, dann MES).

| Spalte | Bedeutung |
|---|---|
| `source` | Quellname in KBONUS-BKG (`kic-…` oder `gaia-dr3-…`) |
| `kic` | Kepler-Input-Catalog-Nummer (leer bei reinen Gaia-Quellen) |
| `gaia_dr3` | Gaia-DR3-Quellnummer |
| `ra_deg`, `dec_deg` | Position (Grad, J2000) aus dem KBONUS-M-Zwerg-Katalog |
| `star_link` | Sternseite bei VizieR (KIC bzw. Gaia DR3) |
| `period_d` | Periode (Tage) |
| `t0_bkjd` | Zeitpunkt eines Transits (BKJD = BJD − 2454833) |
| `duration_h` | Transitdauer (Stunden) |
| `depth_ppm` | Transittiefe (ppm; 10000 ppm = 1 %) |
| `mes` | Multiple Event Statistic (Kepler-Nachweisstärke) |
| `model_score` | Bewertung durch das neuronale Modell |
| `n_transits` | Anzahl beobachteter Transits |
| `odd_even_sigma` | Unterschied der Tiefe zwischen ungeraden und geraden Transits (sigma) |
| `secondary_sigma` | Sekundärsignal bei Phase 0,5 (sigma; negativ = Aufhellung) |
| `season_ratio` | Verhältnis tiefste/flachste Kepler-Saison (leer = nicht bestimmbar) |
| `shared_period_n` | andere Sterne im Bereich mit derselben Periode (0,05 %) |
| `shared_period_expected` | davon zufällig erwartet |
| `phase_aligned_n` | davon zusätzlich phasengleich (Systematik) |
| `rstar_rsun_est` | grober Sternradius (Sonnenradien), aus Gaia DR3 über die M_G-Radius-Beziehung |
| `rp_earth_est` | geschätzter Begleiterradius (Erdradien) = √(Tiefe) × R_Stern |
| `sap_only` | 1 = die KBONUS-Datei hat keinen PSF-Fluss, es wurde der Aperturfluss benutzt (kontaminationsanfällig) |
| `gaia_neighbours_8arcsec` | Gaia-Nachbarn innerhalb 8″ nach der Regel von `vet_range.py` (innerhalb 4″ bis 2 mag schwächer, bis 8″ nur hellere) |
| `koi_match`, `tce_match`, `eb_match` | Treffer im KOI-, DR25-TCE- bzw. Kepler-EB-Katalog (Name, Periode, Abstand) |
| `lc_depth_ppm`, `lc_depth_err_ppm` | Tiefe und Fehler aus der separaten Lichtkurven-Nachprüfung |
| `lc_secondary_ppm`, `lc_secondary_err_ppm` | Sekundärsignal und Fehler aus der Lichtkurven-Nachprüfung |
| `centroid_col_shift_sigma`, `centroid_row_shift_sigma` | Zentroidverschiebung während des Transits (sigma), Spalte/Zeile |
| `empirical_fap` | empirische Fehlalarm-Wahrscheinlichkeit (Vergleich mit 300 Zufallsphasen) |
| `verdict`, `verdict_de` | Urteil von `vet_range.py` (englisch / deutsch) |
| `why`, `why_de` | Begründung (englisch / deutsch) |
| `filter_v2` | `kept` = bleibt nach Filter v2, `removed` = von Filter v2 entfernt |
| `filter_v2_reason` | Grund der Entfernung durch Filter v2 |
| `fold_plot` | Pfad zum Faltungsplot |

### `data/control-comparison.csv`

| Spalte | Bedeutung |
|---|---|
| `rule` | Filterregel (englisch, wie in `vet_range.py`) |
| `rule_de` | Filterregel (deutsch) |
| `rule_type` | `baseline`, `single`, `combo` oder `applied` (tatsächlich umgesetzter Filter v2) |
| `real_survivors` | echte Überlebende nach der Regel |
| `control_survivors` | Kontroll-Überlebende (umgekehrter Fluss) nach der Regel |
| `real_over_control` | Verhältnis echt/Kontrolle |

### Faltungsplots

Jeder Plot zeigt sechs Felder: die volle gefaltete Phase, den Transit mit PSF- und SAP-Fluss, ungerade gegen
gerade Transits, das Sekundärsignal bei Phase 0,5, die Tiefe pro Ereignis und die Zentroidverschiebung.

## Code ausführen

* `python vet_range.py results/hunt-<start>-<end>.csv [--offline] [--no-gaia]`. Benötigt werden numpy und astropy.
  Kataloge werden unter `data/vet-cache/` zwischengespeichert.
* `hunt.py` braucht zusätzlich `kb_common.py`, `vet.py` und die Modellgewichte
  (`results/neb-kepler-block1428.npz`). **Die Modellgewichte sind nicht Teil dieses Pakets.**

## Lizenz

* **Daten und Plots** (`data/`, `plots/`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), siehe `LICENSE-CC-BY-4.0.txt`
* **Code** (`methodology/`): [MIT](https://opensource.org/license/mit), siehe `LICENSE-MIT.txt`

Die zugrunde liegenden KBONUS-Lichtkurven und Katalogdaten werden hier nicht weitergegeben. Für sie gelten die
Bedingungen der jeweiligen Anbieter.

## Quellen

* Kepler Bonus (KBONUS-BKG), MAST: <https://archive.stsci.edu/hlsp/kbonus-bkg>
* Martínez-Palomera et al. 2023, *Kepler Bonus: Light Curves of Kepler Background Sources*: <https://iopscience.iop.org/article/10.3847/1538-3881/ad0727>
* NASA Exoplanet Archive, KOI Cumulative: <https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=cumulative>
* NASA Exoplanet Archive, Kepler DR25 TCE: <https://exoplanetarchive.ipac.caltech.edu/cgi-bin/TblView/nph-tblView?app=ExoTbls&config=q1_q17_dr25_tce>
* Kepler Eclipsing Binary Catalog: <https://keplerebs.villanova.edu/> · VizieR: <https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/151/68>
* Gaia DR3: <https://gea.esac.esa.int/archive/>

## Mikromatrix Sky Lab (Web)

Interaktive Übersicht der Kepler-Suche, der 42 uralten Stätten und der Himmelstafeln: <https://austrianer.github.io/neb-sky-results/>
