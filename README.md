# Rindërtimi i genomit të ADN-së nga reads të zhurmshme

## Përmbledhje

Ky projekt paraqet një metodë për rindërtimin e sekuencës së ADN-së nga reads të shkurtra, të parenditura dhe me gabime. Pipeline-i përdor indeksim me k-mer për të kufizuar krahasimet, verifikon overlap-et me edit distance, ndërton graf të drejtuar me pesha dhe monton reads me një algoritëm greedy. Më pas krijon consensus për korrigjimin e gabimeve dhe, kur jepet një sekuencë reference, raporton variante të mundshme.

Implementimi është projekt demonstrues për vlerësimin e algoritmeve të përpunimit të sekuencave. Rezultatet varen nga mbulimi, parametrat, përsëritjet në genom dhe cilësia e reads. Montimi greedy u zgjodh sepse është i thjeshtë dhe praktik për grafet e këtij projekti; ai zgjedh lidhjen më të fortë lokale dhe nuk bën kërkim global me kthim pas. Optimizimi i saktë i një rruge me peshë në graf mund të kërkojë zgjidhje të problemit NP-vështirë të rrugës Hamiltoniane. Prandaj montimi greedy është kompromis i shpejtësisë, jo garanci për montimin optimal.

## Metoda

1. **Indeksimi dhe kandidatët:** `indexing.py` krijon orientimet forward dhe reverse-complement të reads dhe i indekson me k-mer. `overlap.py` përdor k-mer-at e përbashkët për të votuar çiftet dhe offset-et që mund të mbivendosen.
2. **Verifikimi i overlap-eve:** Kandidatët krahasohen me mospërputhje Hamming kur është e mjaftueshme; përndryshe përdoret edit distance në brez. Kjo lejon gabime pa llogaritur edit distance të plotë për çdo çift reads-esh.
3. **Grafi dhe montimi:** Reads paraqiten si nyje të orientuara. Overlap-et e verifikuara bëhen lidhje të drejtuara, të peshuara sipas gjatësisë dhe cilësisë. Montimi greedy zgjedh lidhje të forta, zgjeron në të dy drejtimet dhe heq reads që provohen plotësisht të përmbajtura në një read më të gjatë.
4. **Consensus-i:** Reads rreshtohen mbi contig-un kryesor. Mbështetja e bazave përdoret për të korrigjuar zëvendësime, inserime dhe fshirje. Për FASTQ, cilësitë e bazave peshojnë votat.
5. **Zbulimi i varianteve:** Contig-et e montuara orientohen dhe krahasohen lokalisht me referencën duke përdorur ankora k-mer. Variantet e gjetura filtrohen sipas mbështetjes së reads dhe klasifikohen si zëvendësime, inserime ose fshirje. Contig-et pa ankora të përdorshme nuk përfshihen në krahasimin me referencën.

## Ekzekutimi

Kërkohet Python 3. Ekzekutimi parazgjedhës përdor 100,000 reads dhe një genom sintetik prej 333,333 bazash.

```bash
python main.py
```

Për një provë më të vogël:

```bash
python main.py --genome-len 5000 --reads 1500
```

Parametrat kryesorë mund të ndryshohen nga komanda:

```bash
python main.py --genome-len 333333 --reads 100000 --read-len 100 --error-rate 0.01 --k 12 --min-overlap 30 --max-error 0.08 --max-neighbors 20
```

Programi mbështet reads FASTA ose FASTQ, përfshirë skedarët `.gz`. Cilësitë FASTQ peshojnë votat në consensus. Referenca është opsionale; pa të, nuk llogaritet saktësia ndaj referencës dhe nuk raportohen variante. Ekzekutimi parazgjedhës me 100,000 reads kërkon shumë kohë dhe memorie; për kontroll të shpejtë përdor shembullin e vogël më sipër.

```bash
python main.py --reads-file reads.fastq --reference reference.fasta --k 15 --min-overlap 40 --max-error 0.08
```

Për simulimin e reads me gjatësi të ndryshme, dublikime dhe mbulim të përqendruar:

```bash
python main.py --genome-len 5000 --reads 1500 --len-jitter 20 --dup-prob 0.05 --hot-fraction 0.2
```

Daljet ruhen në `reconstructed.fasta` dhe `variants_report.txt`. Skedarët e përfshirë në projekt janë gjeneruar me komandën e provës 5,000 bp / 1,500 reads më sipër. Raporti përfshin numrin e reads të rreshtuara në contig-un kryesor, kandidatët, overlap-et, gjatësitë, saktësinë kur ka referencë, variantet, kohën dhe memorien. Mbulimi kundrejt referencës është bashkimi i intervaleve të contig-eve që u orientuan me ankora; saktësia/edit distance llogaritet lokalisht për contig-un kryesor. Vetëm contig-u kryesor korrigjohet me consensus.

Testet e shpejta, përfshirë FASTQ dhe konsensus me cilësi, mund të ekzekutohen me:

```bash
python -m unittest -v
```

## Vlerësimi i shkallëzueshmërisë

Benchmark-et e shkallëzueshmërisë duhen krahasuar vetëm kur kanë të njëjtin konfigurim consensus-i. Për grafikun, krijo një seri të pastër pa consensus:

```bash
python -u scalability.py 300 --no-consensus --out scalability_no_consensus.csv
python -u scalability.py 1200 --no-consensus --out scalability_no_consensus.csv --append
python -u scalability.py 10000 --no-consensus --out scalability_no_consensus.csv --append
python -u scalability.py 50000 --no-consensus --out scalability_no_consensus.csv --append
python -u scalability.py 100000 --no-consensus --out scalability_no_consensus.csv --append
python -u scalability.py 200000 --no-consensus --out scalability_no_consensus.csv --append
python -u scalability.py 300000 --no-consensus --out scalability_no_consensus.csv --append
python plot_results.py --input scalability_no_consensus.csv --output scalability.png
```

Kjo mat indeksimin, kandidatët, verifikimin e overlap-eve dhe montimin. Nuk mat consensus-in, zbulimin e varianteve ose saktësinë ndaj referencës. Për vlerësim të saktësisë dhe varianteve përdor ekzekutimin me consensus në dataset-e më të vogla:

```bash
python -u scalability.py 300 600 1200 --var-limit 1200 --out scalability_with_consensus.csv
```

Mos bashko rreshta me dhe pa consensus në të njëjtin krahasim kohe. `plot_results.py` refuzon CSV të përziera dhe raporton alfat empirike vetëm kur ka të paktën gjashtë madhësi. `scalability.py` përdor memorien kulmore të procesit për të gjitha madhësitë; ekzekuto secilën madhësi në proces të veçantë për të krahasuar memorien. Përshkruaje rritjen e kandidatëve si nën-kuadratike vetëm nëse alpha i matur është nën 2. Këto matje sintetike nuk garantojnë të njëjtën prirje në dataset-e të tjera.

Për matjen e plotë 300,000 reads (mund të kërkojë shumë RAM dhe kohë, ndaj ekzekutoje në Kaggle me burime të mjaftueshme):

```bash
python -u main.py --genome-len 1000000 --reads 300000
```

Koha 2–3 orë nuk është e garantuar nga kodi; mos shto pritje ose punë artificiale. Koha varet nga pajisja dhe algoritmi.

Benchmark-u pa consensus u ekzekutua në Kaggle për gjashtë madhësi reads, secila në proces të veçantë. Rezultatet 300–200,000 reads dhe parametrat janë:

`scalability_no_consensus.csv` përmban përmbledhjen e këtyre matjeve nga dalja e notebook-ut. Kohët e fazave nuk shfaqeshin në screenshot dhe janë lënë bosh; përdor CSV-në origjinale të shkarkuar nga Kaggle nëse duhen edhe ato fusha.

| Reads | Genomi | Kandidatë | Overlap-e | Contig-e | N50 | Contig-u më i gjatë¹ | Koha | Memoria kulmore |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 300 | 1,000 bp | 16,038 | 13,236 | 7 | 997 bp | 99.7% | 2.67 s | 140.7 MB |
| 1,200 | 4,000 bp | 61,465 | 50,232 | 32 | 3,995 bp | 99.9% | 9.61 s | 140.7 MB |
| 10,000 | 33,333 bp | 517,594 | 418,698 | 196 | 33,408 bp | 100.2% | 84.81 s | 420.5 MB |
| 50,000 | 166,666 bp | 2,695,179 | 2,093,012 | 1,016 | 34,932 bp | 79.3% | 430.45 s | 1,986.4 MB |
| 100,000 | 333,333 bp | 5,571,122 | 4,178,021 | 2,085 | 86,955 bp | 64.9% | 878.53 s | 3,956.1 MB |
| 200,000 | 666,666 bp | 11,976,138 | 8,355,689 | 3,999 | 154,392 bp | 76.8% | 1,902.13 s | 8,257.4 MB |

Koha e matur 1,902.13 s për 200,000 reads është rreth 31.7 minuta. Analiza e Kaggle për gjashtë pikat dha alpha 1.02 për kandidatët, 1.01 për kohën dhe 0.65 për memorien. Kandidatët u rritën nën-kuadratikisht në këtë interval të matur. Benchmark-u pa consensus për 300,000 reads nuk është kryer; mos e paraqit si rezultat.

¹ Përqindja krahason contig-un më të gjatë me gjatësinë e genomit; nuk është mbulim i bazave unike. Përqindja e bazave në contig-e kaloi 100% në disa madhësi për shkak të fragmenteve të mbivendosura ose të përsëritura.

Koha e `scalability.py` nis pas krijimit të genomit dhe reads. Në `main.py` raportohen veçmas koha e përgatitjes së inputit, koha e pipeline-it dhe koha totale.

Ekzekutimi i plotë me consensus u krye në Kaggle me `python -u main.py --genome-len 1000000 --reads 300000`. Ai zgjati 3,882.59 s (rreth 64.7 minuta) dhe përdori 10,735.97 MB memorie kulmore. U gjetën 11,907,960 kandidatë dhe 11,035,091 overlap-e. Montimi prodhoi 8,165 contig-e, me gjithsej 2,164,022 baza; contig-u kryesor ishte 561,567 bp. Consensus-i i contig-ut kryesor përfshiu 165,075/300,000 reads (55.0%). Mbulimi 100% është bashkimi i intervaleve të contig-eve, jo një sekuencë e vetme. Edit distance 68 dhe saktësia 0.9999 vlejnë për contig-un kryesor në dritaren lokale. Në simulimin sintetik u gjetën 11/11 mutacionet e futura pa pozitive të rreme. Ky ekzekutim përfundoi më shpejt se 2–3 orë; koha nuk duhet zgjatur artificialisht.

Skedarët `reconstructed.fasta` dhe `variants_report.txt` në këtë projekt janë nga prova e vogël lokale (`python -u main.py --genome-len 5000 --reads 1500`), jo nga ekzekutimi 300k në Kaggle. Për dorëzim, zëvendësoji me skedarët që Kaggle krijoi gjatë ekzekutimit 300k, nëse dëshiron t’i paraqesësh si rezultat të tij.

### Si duhen interpretuar metrikat

- `Reads të rreshtuara në contig-un kryesor (consensus)` numëron reads që mund të rreshtohen mbi contig-un më të gjatë të draftit. Nuk numëron reads të montuara vetëm në contig-e të tjera, prandaj nuk duhet paraqitur si përqindje e reads që gjenden diku në montim.
- `candidate_comparisons` është numri i çifteve të orientuara që kalojnë indeksimin, jo numri i të gjitha krahasimeve të mundshme të reads origjinale. Krahasimi naiv i raportuar është kufiri teorik mbi nyjet e orientuara.
- Pa referencë të njohur, saktësia dhe edit distance ndaj sekuencës origjinale nuk mund të maten për reads reale. Në simulim, projekti e njeh sekuencën e vërtetë dhe mund t'i llogarisë.
- Edit distance dhe identiteti ndaj referencës në `main.py` llogariten për contig-un kryesor brenda dritares ku ai ankorohet. Mbulimi i referencës llogaritet nga intervalet e contig-eve të ankoruara. Këto janë matje të veçanta dhe nuk duhen ngatërruar me një rindërtim të plotë të genomit.
- Variacionet raportohen vetëm kur jepet referencë; filtrimi i tyre përdor mbështetjen e reads. Pa referencë, dallimi mes mutacionit biologjik dhe gabimit të sekuencimit nuk përcaktohet nga të dhënat e vetme.
- Për krahasime të drejta, përdor të njëjtat parametra dhe konfigurim consensus-i në të gjitha madhësitë e dataset-it. Ruaj komandën, versionin e kodit, CSV-në e re dhe konfigurimin e makinës. Mos i përziej matjet me consensus me ato pa consensus ose matjet `tracemalloc` me memorien kulmore të procesit.

Montimi greedy zgjeron contig-et në të dy drejtimet dhe heq reads që provohen plotësisht të përmbajtura, por prapë zgjedh lidhjen më të fortë lokalisht dhe nuk zgjidh në mënyrë globale degëzimet ose përsëritjet. Reads të zhurmshme mund të pengojnë zbulimin e përmbajtjes. Nuk garanton zgjidhje optimale dhe mund të lërë shumë contig-e. Consensus-i kryhet vetëm për contig-un kryesor; kjo mund të kufizojë korrigjimin e fragmenteve më të vogla. Për punë të ardhshme: zgjidhja e degëzimeve me mbështetje/coverage, consensus për contig-et e tjera dhe verifikim paralel i kandidatëve. Rezultatet sintetike nuk garantojnë rindërtim biologjik pa gabime.

## Analiza e parametrave dhe përsëritjeve

Për të krahasuar `k`, gjatësinë minimale të overlap-it dhe normën e lejuar të gabimeve në të njëjtin skenar:

```bash
python parameter_sweep.py --reads 300 --ks 12 --min-overlaps 25 30 --max-overlap-errors 0.05 0.08 --out overlap_parameter_sweep.csv
```

Komanda provon kombinimet e dhëna dhe ruan parametrat bashkë me rezultatet në CSV. Për të krahasuar vetëm `k`:

```bash
python parameter_sweep.py --reads 1200 --ks 10 12 14 16 --out parameter_sweep.csv
```

Benchmark-i i parametrave është eksperimental dhe sintetik; një konfigurim më i mirë në një provë nuk provohet optimal për dataset-e të tjera.

Për të vlerësuar montimin në prani të përsëritjeve:

```bash
python repeats_test.py --genome-len 9000 --reads 2700
```

`repeats_test.py` demonstron kufizimin, jo zgjidhjen e përsëritjeve. Në ekzekutimin historik me 2,700 reads dhe genom 9,000 bp u krijuan 81 contig-e, ndërsa contig-u më i gjatë ishte 5,764 bp. Reads 100 bp nuk përcaktojnë në mënyrë unike përsëritjet 300 bp; montimi greedy mund të fragmentohet ose të zgjedhë degë të gabuar. Projekti nuk pretendon zgjidhje të plotë të përsëritjeve.

## Skedarët kryesorë

| Skedari | Përshkrimi |
|---|---|
| `main.py` | Pipeline-i kryesor, parametrat dhe raportimi. |
| `simulator.py` | Gjenerimi i genomit dhe reads sintetike, përfshirë gabimet dhe orientimin reverse-complement. |
| `indexing.py`, `overlap.py` | Indeksi k-mer, gjenerimi i kandidatëve dhe verifikimi i overlap-eve. |
| `assembler.py`, `consensus.py` | Grafi, montimi greedy dhe consensus-i. |
| `mutations.py`, `filtering.py` | Simulimi, zbulimi dhe filtrimi i varianteve. |
| `scalability.py`, `parameter_sweep.py`, `repeats_test.py` | Matjet e shkallëzueshmërisë, krahasimi i parametrave dhe prova me përsëritje. |
| `plot_results.py`, `test_pipeline.py` | Grafiku i shkallëzueshmërisë dhe testet automatike, përfshirë FASTQ. |
| `scalability_no_consensus.csv`, `scalability_with_consensus.csv`, `parameter_sweep.csv`, `overlap_parameter_sweep.csv` | Rezultate benchmark-u; çdo CSV dokumenton konfigurimin e matur. |
| `reconstructed.fasta`, `variants_report.txt` | Shembuj të daljes së rindërtimit dhe raportit të varianteve. |
| `graph.py` | Demonstrim i pavarur i grafit të overlap-eve. |

`graph.py` përmban një demonstrim të pavarur të statistikave të grafit; pipeline-i kryesor ndërton grafikun dhe monton contig-et në `assembler.py`.

## Kufizime

Montimi greedy është heuristik dhe mund të prodhojë contig-e të shumta, mbivendosje ose mbulim jo të plotë. Rajonet e përsëritura mund të jenë të paqarta kur reads janë më të shkurtra se përsëritja. Përjashtimi i k-mer-ave që shfaqen mbi 200 herë kufizon numrin e kandidatëve, por mund të ulë ndjeshmërinë në rajone të përsëritura. Contig-et përveç atij kryesor nuk korrigjohen me consensus, ndaj variantet në to mund të mos raportohen me të njëjtën besueshmëri. Parametrat `k`, gjatësia minimale e overlap-it, norma e lejuar e gabimit dhe kufiri i fqinjëve ndikojnë në saktësi, kohë dhe memorie.

Reads që përmbajnë simbole jashtë A/C/G/T filtrohen. Referencat që përmbajnë baza të paqarta, si N, nuk mbështeten plotësisht. Rezultatet e simulimit janë të dobishme për vlerësim algoritmik, por nuk përbëjnë validim biologjik ose klinik.
