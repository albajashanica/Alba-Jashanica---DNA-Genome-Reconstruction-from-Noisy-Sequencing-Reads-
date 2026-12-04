Rindertimi i genomit te ADN-se nga reads te zhurmshme
Rreth projektit
Ky projekt rinderton nje sekuence ADN-je nga reads te shkurtra, te parenditura dhe me zhurme. Ai demonstron indeksimin me k-mer, zbulimin e overlap-eve, grafikun e overlap-eve, montimin greedy dhe korrigjimin me consensus. Projekti simulon gjithashtu mutacione dhe mat kohen e ekzekutimit dhe memorien per madhesi te ndryshme te dataset-it.

Projekti mbeshtet te dhena te simuluara dhe reads nga skedare FASTA ose FASTQ, perfshire skedaret .gz. Referenca FASTA eshte opsionale. Pa reference, programi raporton rezultatet e montimit, por nuk zbulon variante.

Si punon
Reads lexohen nga FASTA/FASTQ ose gjenerohen nga simulatori, i cili mund te shtoje gabime dhe orientime reverse-complement.
Per secilin read indeksohen te dy orientimet me k-mer per te gjetur reads qe mund te mbivendosen.
Overlap-et kandidate kontrollohen me edit distance per te vleresuar gjatesine dhe cilesine e tyre.
Overlap-et e verifikuara behen lidhje me peshe ne graf. Montimi greedy zgjedh lidhjet e forta pa i perdorur reads me shume se nje here dhe pa krijuar cikle.
Reads rreshtohen mbi contig-un kryesor. Consensus-i perdor mbeshtetjen me te forte te bazave per te prodhuar sekuencen e korrigjuar.
Kur jepet referenca, sekuenca e rindertuar krahasohet me te per te gjetur dhe vleresuar zevendesime, inserime dhe fshirje.
Skedaret
Skedari	Pershkrimi
main.py	Nis pipeline-in kryesor dhe raporton statistikat.
simulator.py	Gjeneron genome, reads, orientime dhe gabime te simuluara.
indexing.py	Krijon orientimet e reads dhe indeksin k-mer.
overlap.py	Gjen reads kandidate dhe verifikon overlap-et.
graph.py	Shembull i pavarur per statistikat e grafikut te overlap-eve.
assembler.py	Nderton grafikun qe perdor pipeline-i dhe krijon contig-e me metoden greedy.
consensus.py	Rreshton reads, nderton pileup dhe llogarit consensus-in.
mutations.py	Simulon mutacione dhe krahason rindertimin me referencen.
filtering.py	Filtron variantet sipas mbeshtetjes nga reads.
scalability.py	Vlereson projektin per numra te ndryshem reads dhe ruan matjet ne CSV.
plot_results.py	Krijon grafiket nga scalability_results.csv.
reconstructed.fasta	Shembull i sekuences se rindertuar.
variants_report.txt	Shembull i raportit te varianteve.
scalability_results.csv	Matjet e ruajtura te shkallezueshmerise.
scalability_full.csv	Matjet me consensus dhe metrikat e cilesise.
scalability.png	Grafiku i shkallezueshmerise.
Ekzekutimi i projektit
Kerkohet Python 3. Nga dosja e projektit, ekzekuto pipeline-in kryesor:

python main.py
Per nje demonstrim te shpejte:

```bash
python main.py --genome-len 5000 --reads 1500
```

Per te ndryshuar parametrat, per shembull:

python main.py --genome-len 333333 --reads 100000 --read-len 100 --error-rate 0.01 --k 12 --min-overlap 30 --max-error 0.08
Vlerat e parazgjedhura perdorin 100,000 reads dhe genom prej 333,333 bazash. Programi shfaq fazen aktive, kufizon kandidatet ne 20 fqinje per read dhe çaktivizon tracemalloc per dataset-et e medha. Kufiri i fqinjeve zvogelon madhesine e grafikut, por mund te humbase lidhje ne rajone te perseritura.

Kufiri mund te ndryshohet me `--max-neighbors 40`; `--max-neighbors 0` i mban te gjithe fqinjet kandidate. Raporti shfaq kohen e indeksimit, gjenerimit te kandidateve, verifikimit, montimit, consensus-it dhe krahasimit me referencen. Kur ka reference, krahasimi kryhet ne dritaren e gjetur me ankora k-mer. Mbulimi i contig-ut kryesor dhe identiteti i sekuences ne dritaren e krahasuar jane metrika te ndara.

Per te montuar reads nga FASTA ose FASTQ. Nese jepet FASTQ, quality scores peshojne votat e bazave gjate consensus-it:

python main.py --reads-file reads.fastq --k 15 --min-overlap 40 --max-error 0.08
Per te raportuar variantet kundrejt nje reference FASTA:

python main.py --reads-file reads.fastq --reference reference.fasta --k 15 --min-overlap 40 --max-error 0.08
Reads me simbole jashte A/C/G/T hiqen nga hyrja. Per shume reads ose referenca te gjata, zgjidh k dhe pragjet sipas gjatesise se reads dhe mbulimit.

Programi shtyp raportin dhe ruan te gjitha contig-et te reconstructed.fasta; contig-u i pare eshte consensus-i i korrigjuar. Variantet ruhen te variants_report.txt dhe vleresohen kundrejt contig-ut kryesor.

Vleresimi i shkallezueshmerise
Per te matur indeksimin, gjenerimin e kandidateve, verifikimin e overlap-eve dhe montimin:

python -u scalability.py 25000 50000 100000 --no-consensus --out scalability_results.csv
Kjo komande mat 25,000, 50,000 dhe 100,000 reads. Matja e kohes fillon pas simulimit te genomit dhe reads, prandaj nuk perfshin gjenerimin e inputit. --no-consensus kapercen consensus-in dhe zbulimin e varianteve, prandaj kolonat perkatese ne CSV mbeten bosh. Krahasimet naive ne CSV jane numer teorik; kandidatet jane numri i gjeneruar nga indeksi. Testi me 200,000 reads nuk eshte kryer; kostoja e tij duhet paraqitur si vleresim, jo si rezultat eksperimental. Koha dhe memoria varen nga kompjuteri.

Matjet me consensus dhe vleresimin e varianteve jane ruajtur te scalability_full.csv. Per t'i perseritur:

python -u scalability.py 300 600 1200 --var-limit 1200 --out scalability_full.csv
Reads	Reads te rreshtuara (%)	Saktesia kundrejt mostres	Mutacione te sakta / te verteta	Pozitive te rreme	Te humbura	Koha e pipeline-it (s)	Memoria (MB)
300	100.0	0.9920	3 / 3	0	0	3.50	10.3
600	95.8	0.9995	6 / 6	0	0	7.37	20.2
1,200	96.4	0.9975	13 / 13	0	0	14.48	40.1
Koha e pipeline-it mat indeksimin, gjenerimin e kandidateve, verifikimin, montimin dhe consensus-in; nuk perfshin simulimin e genomit dhe reads. Variantet llogariten deri ne --var-limit. Matjet e vogla perdorin tracemalloc, ndersa testet mbi 10,000 reads perdorin memorien kulmore te procesit, prandaj vlerat e memories nuk jane plotesisht te krahasueshme. Indeksi heq k-mer-at qe shfaqen mbi 200 here, gje qe mund te ule ndjeshmerine ne rajone shume te perseritura.

Matjet e perfshira ne projekt
Reads	Kandidate	Overlap-e	Contig-u me i gjate	Koha (s)	Memoria kulmore (MB)
25,000	1,302,892	1,046,215	56.0%	368.03	744.7
50,000	2,697,710	2,092,990	79.5%	541.17	1,287.6
100,000	5,553,648	4,177,526	99.8%	1,031.69	2,138.1
Keto matje perdorin --no-consensus; koha nuk perfshin simulimin, consensus-in apo zbulimin e varianteve. Ato jane marre pa kufirin prej 20 fqinjesh qe perdor main.py; scalability.py merr parasysh te gjithe kandidatet qe gjen indeksi. Memoria per dataset-et e medha eshte kulmi i procesit dhe mund te perfshije kulmin e arritur ne testet e meparshme ne te njejtin proces; per krahasim te pavarur, ekzekuto secilen madhesi vecmas. total_contig_bases_pct mbi 100% tregon se contig-et e vogla permbajne fragmente te mbivendosura ose te dyfishuara; nuk eshte vleresim i gjatesise se genomit. Metrika permbledhese ketu eshte gjatesia e contig-ut me te gjate. CSV-te e ruajtura jane nga ekzekutimet e meparshme; kodi i tanishem shton edhe N50 ne ekzekutimet e ardhshme. Mos nxirr perfundim per shkallezim sublinear nga vetem tri pika matjeje.

Rezultati 100,000 reads i raportuar me pare kishte 93.7% reads te perdorura ne contig-un kryesor, 317,442 baza te rindertuara ndaj references 333,333 (rreth 95.2% e gjatesise), identitet 0.9522, 11/11 variante te futura te zbuluara, kohe 152,527.14 s dhe memorie kulmore 12,925.27 MB. Ky eshte rezultat i dhene nga ekzekutimi ne Kaggle para rregullimit te krahasimit me reference; nuk eshte riekzekutuar pas ndryshimit te kodit dhe nuk duhet paraqitur si rezultat i versionit te ri. Ekzekutimi 100,000 reads ne `scalability_results.csv` eshte tjeter test, pa consensus.

Ne proven lokale pas ndryshimeve, `python main.py --genome-len 5000 --reads 5000` perfundoi ne 122.02 s: 2,991 baza consensus, 59.9% mbulim, identitet 0.9868, dhe 6/11 mutacione te futura u gjeten. Prandaj kjo prove e vogel nuk konfirmon 11/11 dhe tregon se montimi greedy mund te humbase mbulim edhe me mbulim te larte te reads. Prova me 1,500 reads ne genom 5,000 bp krahasoi kufirin: 20 fqinje dha 97.7% reads te perdorura, 47 contig-e dhe 42.86 s; 40 dha 97.1%, 38 contig-e dhe 61.57 s; pa kufi dha 92.3%, 37 contig-e dhe 68.09 s. Te treja arriten 100% mbulim ne kete prove sintetike, ndaj 20 u la si parazgjedhje per rezultat me te mire perdorimi dhe kohe. Ky rezultat i vogel nuk garanton te njejtin rend ne 30k/100k reads. Prova me `--len-jitter 20 --dup-prob 0.05 --hot-fraction 0.2` ne 1,500 reads perfundoi ne 28.64 s: 93.7% reads te perdorura, 98.1% mbulim, identitet 0.9931 dhe 11/11 mutacione te gjetura. Prova `python repeats_test.py --genome-len 9000 --reads 2700` prodhoi 81 contig-e; me i gjati ishte 5,764 baza. Kjo tregon fragmentim, por contig-u me i gjate ende perfshin pjese te perseritjes, ndaj nuk verteton zgjidhje te sakte te lokuseve te perseritura. Keto jane prova sintetike te vogla; nuk garantojne te njejten sjellje ne dataset-e me te medha.

Per te krijuar grafikun nga scalability_results.csv:

python plot_results.py
Skripti lexon scalability_results.csv dhe ruan scalability.png. Per te grafikuar nje CSV tjeter, vendose ate me kete emer para ekzekutimit te skriptit.

Rezultatet e raportuara
Pipeline-i raporton numrin e reads te rreshtuara ne contig-un kryesor, kandidatet dhe overlap-et e verifikuara, cilesine mesatare te overlap-eve, gjatesine e rindertimit, edit distance-in, saktesine kundrejt mostres se simuluar, variantet e zbuluara, kohen e ekzekutimit dhe memorien kulmore. Ky numer reads nuk do te thote qe secili read eshte perfshire ne montimin e te gjitha contig-eve.

Pozicionet e varianteve ne variants_report.txt numerohen duke filluar nga 0, ne perputhje me indeksimin e vargjeve ne Python.

Kerkesat dhe zbatimi
| Kerkesa | Skedari / metoda | Gjendja |
|---|---|---|
| Indeksim dhe gjenerim kandidatësh | `indexing.py`, `overlap.py` | Zbatohet me indeks k-mer; krahasimet ulen ndjeshem kundrejt numrit teorik n^2. |
| Overlap i perafert dhe graf | `overlap.py`, `assembler.py` | Edit distance ne brez dhe graf i drejtuar me pesha. |
| Rindertim dhe korrigjim gabimesh | `assembler.py`, `consensus.py` | Montim greedy dhe consensus; testet tregojne se mbulimi mund te jete i ulet. |
| Mutacione / variante | `mutations.py`, `filtering.py` | Krahasim me reference dhe numerim TP/FP/FN; kerkon reference. |
| Shkallezueshmeri, kohe, memorie | `scalability.py` | Matje te ruajtura deri ne 100k pa consensus; N50 perfshihet ne ekzekutimet e ardhshme. |
| Reads me orientime, gjatesi e mbulim te ndryshem | `simulator.py` | Reverse-complement mbulohet; simulatori tani mundeson edhe dublikime, jitter gjatesie dhe rajon me mbulim te larte. |

Kufizime
Montimi greedy eshte heuristik dhe mund te mos zgjidhe sakte rajonet e perseritura ose overlap-et e paqarta. Prova lokale 5k konfirmon kete rrezik (59.9% mbulim dhe 6/11 variante), ndaj mos e paraqit projektin sikur garanton rindertim te plote. Perseritjet 300 bp jane me te gjata se reads 100 bp dhe mund te krijojne contig-e te ndara. Kufiri `--max-neighbors` mund te humbase lidhje; k-mer-at qe shfaqen mbi 200 here hiqen nga indeksi. Inputet FASTA/FASTQ lexohen me gjatesi te ndryshme, por reads qe permbajne simbole jashte A/C/G/T hidhen poshte ne heshtje; referencat me N nuk mbeshteten mire. Variantet nuk raportohen pa reference. Matjet e ruajtura deri ne 100,000 reads perdorin `--no-consensus`, ndaj nuk vertetojne cilesine e rindertimit ne ate shkalle. `indexing.find_candidates` eshte implementim i hershem i paperdorur; `graph.py` eshte shembull i pavarur, ndersa pipeline perdor `assembler.py`. Rezultatet varen nga parametrat dhe mbulimi. Projekti eshte demonstrues dhe nuk eshte mjet i validuar per perdorim klinik.
