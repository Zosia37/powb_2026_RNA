# Potok RNA-seq: różnicowa ekspresja genów *Staphylococcus aureus* (Nextflow)

**Anastasiya Pautarak i Zofia Sikorska** 

Potok Nextflow do analizy różnicowej ekspresji genów (DGE) z sparowanych odczytów RNA-seq. Porównuje mutanta (`mt`) ze szczepem dzikim (`wt`) *S. aureus* RN4220 w fazie wzrostu logarytmicznego, po 3 powtórzenia biologiczne w każdej grupie.

## Etapy

| Proces | Narzędzie | Działanie |
| --- | --- | --- |
| `salmonIndex` | Salmon | indeks transkryptów referencyjnych (`refs/rn.fna`) |
| `filterReads` | fastp | filtrowanie i przycinanie odczytów: średnia jakość ≥ 30, długość ≥ 20 nt, przycinanie końców o średniej jakości < 30 |
| `salmonQuant` | Salmon | kwantyfikacja ekspresji dla każdej próbki (biblioteka `ISR`) |
| `salmonQuantMerge` | Salmon | tabela liczby odczytów (`NumReads`) wszystkich próbek |
| `quantMetadata` | Nextflow (`exec:`) | tabela próbka → grupa, odczytana z nazw plików |
| `calculateDGE` | DESeq2, tximport | DGE `mt` vs `wt`; geny z ≥ 10 odczytami w ≥ 2 próbkach; zawężanie log2FC metodą apeglm |
| `plotResults` | matplotlib | wykres wulkaniczny (volcano plot) |

## Wymagania

- Conda (Miniforge)
- Nextflow 25.10 (potok używa typowanych procesów: `nextflow.enable.types = true`)

Każdy proces ma własne środowisko Conda z wersjami przypiętymi w `envs/*.yml`. Nextflow tworzy je automatycznie przy pierwszym uruchomieniu.

## Dane wejściowe

Odczyty pochodzą z serwera obliczeniowego Celsius, udostępnionego w ramach kursu, i nie są częścią repozytorium. Trzeba umieścić 12 plików FASTQ w katalogu `reads/`:

```text
reads/rn_<grupa>_lg_<powtórzenie>_R{1,2}.fastq.gz
```

gdzie `<grupa>` to `wt` lub `mt`, a `<powtórzenie>` to 1–3. Grupa i nazwa próbki są odczytywane z nazwy pliku.

## Uruchomienie

```bash
conda env create -f envs/powb-next.yml
conda activate powb-next
nextflow run main.nf -resume
```

`-resume` pomija etapy wykonane we wcześniejszym przebiegu. Parametry z `nextflow.config` można zmienić w wierszu poleceń, np.:

```bash
nextflow run main.nf -resume --maxCpus 8 --alpha 0.01
```

| Parametr | Domyślnie | Znaczenie |
| --- | --- | --- |
| `maxCpus` | 32 | maksymalna liczba rdzeni |
| `refTrans` | `refs/rn.fna` | transkrypty referencyjne (FASTA) |
| `reads` | `reads/rn_*_lg_*_R1.fastq.gz` | wzorzec plików R1 (pliki R2 są dobierane automatycznie) |
| `libType` | `ISR` | typ biblioteki dla `salmon quant` |
| `refGroup` | `wt` | grupa referencyjna |
| `alpha` | 0.05 | próg FDR (`padj`) |
| `lfcCutOff` | 1.0 | próg \|log2FC\| na wykresie |

## Wyniki

| Plik | Zawartość |
| --- | --- |
| `results/dge.tsv` | wyniki DESeq2: `baseMean`, `log2FoldChange`, `lfcSE`, `pvalue`, `padj` |
| `results/numreads_merged.tsv` | liczba odczytów na transkrypt w każdej próbce |
| `results/dgeplot.png` | wykres wulkaniczny |
| `results/reports/` | raporty fastp (HTML, JSON) |
| `reports/report.html`, `reports/timeline.html` | raport wykonania i oś czasu Nextflow |

### Jakość odczytów

Sześć bibliotek zawierało razem 54,0 mln odczytów o długości 75 nt (7,8–10,0 mln na próbkę, R1 + R2). Po filtrowaniu fastp zostało 52,5 mln odczytów (97,3%). Odrzucone odczyty to głównie odczyty niskiej jakości; odczytów za krótkich po przycięciu było niewiele (0,1–0,3%). Odsetek zasad o jakości ≥ Q30 wzrósł po filtrowaniu do 97,1–98,3%.

Biblioteki mutanta miały nieco niższą jakość niż biblioteki szczepu dzikiego: Q30 95,5–95,8% wobec 97,4–97,6% przed filtrowaniem. Po filtrowaniu zostało w nich 95,9–96,6% odczytów, a w bibliotekach szczepu dzikiego 98,1–98,4%. Różnica jest niewielka i nie wpływa na dalszą analizę, ale widać ją w raportach fastp.

### Różnicowa ekspresja (mt vs wt)

Z 3334 transkryptów (w tym 477 małych RNA, `srn_*`) 2243 przeszły filtr liczby odczytów (≥ 10 odczytów w ≥ 2 próbkach). Pozostałe 1091 transkryptów (718 genów i 373 małe RNA) miały za mało odczytów i mają w `dge.tsv` wartości `NA`. Testowanych było więc tylko 104 z 477 małych RNA.

215 transkryptów różni się istotnie między grupami (`padj` < 0,05): 100 ma wyższą ekspresję u mutanta, a 115 niższą. Zmiany są jednak umiarkowane: największa bezwzględna wartość log2FC po zawężeniu apeglm wynosi 1,81, czyli ok. 3,5-krotna zmiana. Tylko 17 transkryptów zmienia ekspresję co najmniej dwukrotnie (|log2FC| ≥ 1): 8 w górę i 9 w dół.

Wyraźnie wyróżnia się `SAOUHSC_00369`: ma wysoką ekspresję (średnio ok. 1800 odczytów), log2FC 1,41 i `padj` 1,7 × 10⁻⁹⁵, o ponad 60 rzędów wielkości niższe niż każdy inny transkrypt. Wśród genów o niższej ekspresji u mutanta są pary sąsiednich loci (`SAOUHSC_00898`/`00899`, `SAOUHSC_01990`/`01991`, `SAOUHSC_02241`/`02243`), które mogą należeć do wspólnych operonów. Na liście są też dwa małe RNA o wyższej ekspresji u mutanta: `srn_1490_Sau6477` i `srn_3780_Teg13`.

| Transkrypt | log2FC | padj | baseMean |
| --- | ---: | ---: | ---: |
| SAOUHSC_00369 | 1,41 | 1,7 × 10⁻⁹⁵ | 1775 |
| SAOUHSC_00912 | 1,13 | 4,0 × 10⁻²⁶ | 511 |
| srn_1490_Sau6477 | 1,64 | 4,9 × 10⁻¹⁹ | 151 |
| SAOUHSC_00435 | 1,18 | 2,4 × 10⁻⁷ | 89 |
| SAOUHSC_01991 | −1,16 | 3,6 × 10⁻⁷ | 768 |
| SAOUHSC_02144 | 1,81 | 8,1 × 10⁻⁶ | 31 |
| SAOUHSC_02241 | −1,29 | 1,3 × 10⁻⁵ | 54 |
| SAOUHSC_02243 | −1,56 | 1,3 × 10⁻⁵ | 39 |
| SAOUHSC_03025 | 1,61 | 3,3 × 10⁻⁵ | 35 |
| SAOUHSC_00400 | −1,08 | 8,9 × 10⁻⁵ | 99 |
| SAOUHSC_00899 | −1,12 | 1,9 × 10⁻⁴ | 1673 |
| SAOUHSC_01990 | −1,15 | 4,5 × 10⁻⁴ | 491 |
| SAOUHSC_00347 | 1,60 | 4,5 × 10⁻⁴ | 23 |
| srn_3780_Teg13 | 1,13 | 6,2 × 10⁻⁴ | 43 |
| SAOUHSC_00010 | −1,36 | 6,8 × 10⁻⁴ | 28 |
| SAOUHSC_00898 | −1,11 | 5,3 × 10⁻³ | 1578 |
| SAOUHSC_00012 | −1,03 | 2,9 × 10⁻² | 17 |

Na wykresie wulkanicznym czerwone punkty to te 17 transkryptów (|log2FC| ≥ 1 i `padj` ≤ 0,05). Wykres jest prawie symetryczny, co zgadza się z podobną liczbą genów o wyższej i niższej ekspresji.

![Wykres wulkaniczny: mt vs wt](results/dgeplot.png)

## Struktura

```text
.
├── main.nf            # definicja potoku
├── nextflow.config    # parametry i konfiguracja wykonania
├── bin/               # szablony skryptów: dge.r (DESeq2), dgeplot.py (wykres)
├── envs/              # środowiska Conda
├── refs/rn.fna        # transkrypty referencyjne
└── results/           # wyniki
```

## Licencja

GPL-3.0, pełny tekst w pliku [LICENSE](LICENSE).
