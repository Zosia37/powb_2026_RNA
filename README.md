# Potok RNA-seq: różnicowa ekspresja genów *Staphylococcus aureus* (Nextflow)

**Anastasiya Pautarak i Zofia Sikorska**  
Potoki obliczeniowe w bioinformatyce (WBT-BINF2-1.15), Uniwersytet Jagielloński, 2025/2026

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

Odczyty pochodzą z serwera obliczeniowego Celsius, udostępnionego w ramach kursu, i nie są częścią repozytorium. Umieść 12 plików FASTQ w katalogu `reads/`:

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

Z 3334 transkryptów 2243 przeszły filtr liczby odczytów. 215 z nich różni się istotnie między grupami (`padj` < 0,05), a 17 również co najmniej dwukrotnie (|log2FC| ≥ 1): 8 ma wyższą ekspresję u mutanta, a 9 niższą.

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
