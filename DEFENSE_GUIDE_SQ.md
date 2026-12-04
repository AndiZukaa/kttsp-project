# Udhëzues për mbrojtjen e projektit KTTSP

Ky udhëzues shpjegon kodin që është në repository. Përdore për të kuptuar vendimet algoritmike dhe për t'u përgatitur për pyetjet; gjatë mbrojtjes thuaj qartë se zgjidhja është e vlefshme, por heuristika nuk provon optimumin global.

## 1. Përmbledhja e projektit

Projekti zgjidh instancën `easy.kttsp` të problemit Keplerian Tomato Traveling Salesperson. Ka 49 domate që lëvizin në orbita rreth Hënës. Anija duhet t'i vizitojë të gjitha pa përsëritje dhe të përfundojë sa më shpejt.

Kostoja e kalimit nga domatja `i` te domatja `j` varet nga koha kur nisesh dhe nga koha e fluturimit. Prandaj problemi nuk është TSP klasik me një kosto fikse për çdo çift. Për çdo kalim llogaritet një transferim Lambert dhe shuma e dy ndryshimeve të shpejtësisë, njëri në nisje dhe tjetri në mbërritje.

## 2. Modeli matematikor

Kromozomi i përdorur nga projekti është:

```text
x = [t1, ..., t(N-1), tof1, ..., tof(N-1), π1, ..., πN]
```

- `ti`: dita e nisjes për transferimin `i`.
- `tofi`: kohëzgjatja e transferimit `i`, në ditë.
- `πi`: indeksi i domates në pozitën `i` të itinerarit.
- `N`: numri i domateve.

Për `N=49`, ka `3N-2 = 145` vlera: 48 kohë nisjeje, 48 kohë fluturimi dhe 49 indekse domatesh. Ka 48 kalime, sepse duhen `N-1` harqe për të vizituar `N` nyje në një rrugë.

Funksioni objektiv është koha e mbërritjes te domatja e fundit:

```text
f(x) = t_(N-1) + tof_(N-1)
```

Kushtet kryesore janë:

1. `π` është permutim i indekseve `0 ... N-1`; çdo domate vizitohet një herë.
2. Nuk nisesh nga domatja pasuese para se të mbërrish: `ti + tofi <= t_(i+1)`.
3. Çdo transferim ka `ΔV <= 100 m/s`, ose deri `600 m/s` kur përdoret një nga maksimumi pesë përjashtimet.
4. Koha e misionit nuk kalon kufirin e instancës.
5. Koha e fluturimit respekton minimumin e instancës.

Lejohet pritja në secilën domate. Pritja mund ta bëjë të mundur një transferim që përndryshe s'do ta kalonte kufirin e ΔV-së.

## 3. Rezultati aktual

- Koha e misionit: **166.1147063896 ditë**.
- Domate të vizituara: **49 nga 49**.
- Përjashtime të përdorura: **5 nga 5**.
- Kontrolli zyrtar ktheu: `[166.11470638958843, 0, 0, 0, 0]`.
- Zerot tregojnë se kufizimet e permutimit, ΔV-së dhe rendit kohor nuk kanë shkelje, dhe se buxheti i përjashtimeve nuk është tejkaluar.

Ky rezultat vërteton realizueshmërinë e itinerarit. Nuk vërteton se nuk ekziston një itinerar më i shpejtë.

## 4. Si kalon zgjidhja nëpër kod

### Hapi A — Ngarkimi i problemit dhe matricave

`src/kttsp_class.py` lexon parametrat e instancës dhe krijon orbitën Kepleriane të secilës domate me PyKEP. `solver.py` ngarkon tri matrica të parapërllogaritura:

- `dv_matrix.npy`: ΔV-ja e mostrës së njohur për harkun.
- `tstart_matrix.npy`: koha e nisjes për atë mostër.
- `tof_matrix.npy`: koha e fluturimit për atë mostër.

Matrica e transferimeve është **e drejtuar**: `i -> j` nuk duhet të kushtojë njësoj si `j -> i`. Matricat janë sugjerime për kërkimin, jo prova përfundimtare.

### Hapi B — Grafi dhe MILP-ja e itinerarit fillestar

Në graf, çdo hark merr një kategori:

- `2`: hark normal, nën kufirin e zakonshëm të ΔV-së.
- `1`: hark që kërkon një përjashtim.
- `0`: hark i panjohur ose i paprovuar.

`static_hamilton_path()` përdor MILP për të gjetur një rrugë që prek çdo nyje. Shton një nyje ndihmëse `dummy`, e cila lidh fillimin dhe fundin e rrugës dhe e kthen problemin në cikël Hamiltonian.

Variablat binare tregojnë nëse zgjidhet harku `i -> j`. Kufizimet kërkojnë një hyrje dhe një dalje për secilën nyje, si dhe jo më shumë se pesë harqe të kategorisë exception. Variablat ndihmëse sipas renditjes dhe kufizimet Miller–Tucker–Zemlin (MTZ) ndalojnë nënciklet e shkëputura.

Funksioni i kostos këtu nuk është koha e fluturimit: harqet normale marrin penalitet `0`, exception `1`, kurse harqet e panjohura penalitet të lartë. Kjo MILP prodhon një **renditje fillestare me penalitet të ulët**; nuk e gjen vetë kohën optimale të misionit.

### Hapi C — Riparimi i harqeve të panjohura

`refine_feasibility_graph()` provon rrugën e propozuar. Nëse has hark të panjohur, `minimum_sampled_dv()` teston një rrjet kohësh nisjeje dhe kohësh fluturimi, pastaj përdor optimizimin lokal Nelder–Mead rreth mostrave premtuese.

Çdo hark i pranuar rikontrollohet me `KTTSP.compute_transfer()`. Nëse ΔV-ja është mbi pragun 600 m/s, harku shënohet i ndaluar dhe MILP-ja provohet përsëri.

Kjo fazë është heuristike: rrjeti numerik mund të mos kapë çdo dritare të mundshme transferimi.

### Hapi D — Dekodimi dhe kërkimi i renditjeve

`RouteGenerator.decode()` merr një permutim kandidatësh dhe e ndan në fragmente rrugësh me harqe normale. Pastaj përpiqet t'i bashkojë fragmentet, së pari me harqe normale e më pas duke përdorur buxhetin e exception-eve.

`make_neighbor()` krijon renditje të afërta duke përdorur tri lëvizje:

- **Swap:** ndërron dy domate.
- **Reverse:** kthen rendin e një segmenti.
- **Relocate:** heq një domate dhe e fut në pozitë tjetër.

Kërkimi pranon gjithmonë përmirësimet. Përkohësisht mund të pranojë edhe një renditje më të ngadaltë me probabilitet `exp(-Δ/T)`. Kjo është ideja e **simulated annealing**: në fillim eksploron më lirshëm, pastaj temperatura bie dhe kërkimi bëhet më zgjedhës. `--seed` bën zgjedhjet e rastësishme të përsëritshme.

### Hapi E — Planifikimi kohor me programim dinamik

`TransferOracle.earliest()` kërkon një transferim të realizueshëm nga koha aktuale e mbërritjes. Provon kohë nisjeje dhe kohë fluturimi kandidate, rafinon mostrat premtuese me Nelder–Mead dhe kontrollon ΔV-në me llogaritjen Lambert. Cache ruan rezultatet e pyetjeve të përsëritura.

`schedule_route()` bën **programim dinamik** për një renditje të caktuar. Gjendja ruan kohën më të hershme të mbërritjes për secilin numër exception-esh të përdorura: `0, 1, ..., E`.

Pse mjafton vetëm mbërritja më e hershme për secilin numër exception-esh? Sepse pritja lejohet. Nëse një gjendje mbërrin më herët se tjetra me të njëjtin numër exceptions, mund të presë deri te koha e gjendjes më të vonshme dhe të vazhdojë me të njëjtat mundësi. Prandaj gjendja e vonshme nuk sjell avantazh.

### Hapi F — Kontrolli zyrtar dhe raportimi

`validate_chromosome()` rillogarit të gjitha 48 transferimet me klasën e instancës dhe kontrollon renditjen, kohët, ΔV-në dhe numrin e exceptions. `KTTSP.fitness()` është krahasimi me funksionin zyrtar të problemit. Vetëm një kromozom i vlefshëm ruhet te `solution.json`.

`validate_solution.py` shtyp kohën totale dhe raportin për çdo hark: `From->To`, pritjen, nisjen, kohën e fluturimit, mbërritjen, ΔV-në dhe nëse transferimi përdor exception.

## 5. Analiza e kompleksitetit

Përdori këto simbole:

- `N`: numri i domateve.
- `E`: numri maksimal i exception-eve; këtu `E=5`.
- `C_L`: kostoja e një ose më shumë llogaritjeve Lambert.
- `C_T`: kostoja e një pyetjeje të `TransferOracle`, përfshirë mostrat dhe rafinimin numerik.

| Pjesa | Analiza |
|---|---|
| Matricat dhe grafi | Hapësirë `O(N²)` për tri matricat dhe grafikun. |
| MILP Hamiltonian | Rreth `O(N²)` variabla harqesh dhe `O(N²)` kufizime MTZ; problemi është NP-hard dhe koha më e keqe mund të jetë eksponenciale. |
| Programimi dinamik | Deri `E+1` gjendje për secilin prej `N-1` transferimeve: rreth `O(N E C_T)` kohë plus kostoja e orakullit. |
| Lëvizja lokale | Një swap/reverse/relocate kërkon kohë lineare në gjatësinë e permutimit; dekodimi dhe planifikimi kushtojnë më shumë. |
| Hapësira e plotë e renditjeve | `N!`; algoritmi nuk i enumeron të gjitha. Ai kërkon një pjesë me heuristika. |

`C_T` nuk është konstante fikse: numri i mostrave dhe iteracioneve të Nelder–Mead ndikojnë në kosto. Për këtë arsye nuk duhet pretenduar se i gjithë solver-i është polinomial ose se kërkimi gjen optimumin global.

## 6. Pyetje të mundshme të profesorit

### Modeli dhe grafi

**1. Çfarë e dallon këtë nga TSP klasik?**  
Në TSP klasik kostoja e harkut zakonisht është fikse. Këtu ΔV-ja dhe realizueshmëria varen nga koha e nisjes dhe kohëzgjatja e fluturimit. Për këtë arsye grafi është i drejtuar dhe kohor.

**2. Pse nevojiten `N-1` transferime?**  
Një rrugë që viziton `N` nyje ka një hark mes çdo çifti pasues, pra `N-1` harqe. Nuk kërkohet kthim në pikën fillestare.

**3. Çfarë përmban kromozomi dhe pse ka 145 vlera?**  
Ka `N-1` nisje, `N-1` kohë fluturimi dhe `N` indekse, pra `3N-2`. Me `N=49`, `147-2=145`.

**4. Pse përdoret graf i drejtuar?**  
Transferimi `i -> j` dhe ai `j -> i` kanë pozicione, shpejtësi relative dhe kohë të ndryshme; kostoja nuk është simetrike.

**5. Pse lejohet pritja?**  
Një anije mund të presë në orbitë deri sa të hapet një dritare transferimi me ΔV të lejueshme. Pritja llogaritet në kohën totale.

### Algoritmet

**6. Pse MILP-ja nuk e zgjidh të gjithë problemin?**  
MILP-ja përdor një graf statik me kategori harkesh dhe krijon renditje fillestare. Nuk modelon saktë varësinë e çdo ΔV-je nga koha. Planifikimi kohor bëhet më pas me orakullin Lambert dhe DP-në.

**7. Çfarë bëjnë kufizimet MTZ?**  
Ato vendosin renditje ndihmëse për nyjet dhe ndalojnë cikle të vogla të shkëputura. Kështu, zgjidhja është një rrugë Hamiltoniane e vetme, jo disa cikle.

**8. Çfarë është dekodimi shumëhapësh?**  
Permutimi fillestar ndahet në segmente që lidhen me harqe të njohura. Segmentet bashkohen së pari me kalime normale, pastaj me kalime exception kur duhet.

**9. Çfarë është simulated annealing këtu?**  
Kërkimi krijon fqinjë me swap, reverse ose relocate. Përmirësimet pranohen; edhe një zgjidhje më e keqe mund të pranohet me probabilitet `exp(-Δ/T)`. Temperatura `T` ulet me kalimin e kohës, duke zvogëluar pranimin e hapave të këqij.

**10. Pse programim dinamik për exception-et?**  
Numri i përdorur i exception-eve është buxhet i vogël. DP-ja mban gjendje për secilin numër nga zero deri në pesë dhe zgjedh mbërritjen më të hershme për atë gjendje.

**11. Pse ruhet vetëm mbërritja më e hershme në secilën gjendje?**  
Sepse pritja lejohet. Gjendja më e hershme mund të presë dhe të imitojë gjendjen më të vonshme, por jo anasjelltas.

**12. Çfarë bën Nelder–Mead?**  
Është optimizues pa gradient që përpiqet të rafinojë kohën e nisjes dhe kohëzgjatjen pranë mostrave premtuese. Nuk jep provë për minimum global.

### Kompleksiteti dhe cilësia

**13. Pse problemi është i vështirë?**  
Ka deri `N!` renditje vizitash dhe për çdo renditje duhen zgjedhur kohë transferimi. Problemet Hamiltoniane janë NP-hard.

**14. A garanton kodi zgjidhjen optimale?**  
Jo. Ai garanton vetëm se kromozomi i ruajtur kalon validimin e kufizimeve. Heuristikat mund të mos provojnë të gjitha renditjet dhe të gjitha dritaret kohore.

**15. Çfarë është kompleksiteti i DP-së?**  
Ka deri `E+1` gjendje për secilin prej `N-1` hapave. Në mënyrë të thjeshtuar: `O(N E)` gjendje/tranzicione, por çdo tranzicion përfshin një kërkim transferimi me kosto `C_T`.

**16. Pse cache?**  
I njëjti çift domatesh, kohë gatishmërie dhe kufi ΔV mund të kërkohet përsëri. Cache shmang përsëritjen e mostrave dhe optimizimit Lambert.

**17. Çfarë do të thotë 166.114706 ditë?**  
Është koha totale nga fillimi deri te mbërritja në domaten e fundit. Është vlera e objektivit për itinerarin e vlefshëm.

**18. Çfarë kuptimi kanë zerot e `fitness`?**  
Ato tregojnë se kufizimet përkatëse nuk kanë shkelje. Vlera e parë është objektivi; vlerat pas saj janë kufizime, jo hapa të algoritmit.

**19. Pse rezultati mund të ndryshojë mes ekzekutimeve?**  
Kërkimi përdor zgjedhje të rastësishme dhe optimizim numerik. `--seed` e bën rastësinë e kontrolluar të riprodhueshme.

**20. Çfarë garanton validimi zyrtar?**  
Rillogarit ΔV-të me funksionin e sfidës dhe kontrollon renditjen, kohët, exception-et dhe kohën finale. Provon vlefshmërinë, jo optimalitetin.

**21. Si do ta përmirësoje për medium/hard?**  
Do të rralloja kandidatët e harkut me kritere dinamike, do të përdorja fillime të shumta/parallel search, do të cache-oja më me efektivitet dhe do të profilizoja oracle-in. Çdo ndryshim do të krahasohej me verifikuesin zyrtar.

**22. Pse matrica statike nuk mjafton?**  
Një transferim që funksionon në një epoch mund të dështojë në epoch tjetër. Matrica përdoret si sugjerim; Lambert-i kontrollon kohën konkrete të çdo kandidati.

## 7. Fjalor i shkurtër

- **Nyje / vertex:** një domate.
- **Hark / edge:** transferim i drejtuar nga një domate te tjetra.
- **Permutim:** renditje ku çdo indeks shfaqet një herë.
- **Kromozom:** kodimi i plotë i renditjes dhe kohëve.
- **ΔV:** ndryshimi i shpejtësisë i nevojshëm për transferim.
- **Exception:** kalim me `100 < ΔV <= 600 m/s`, deri në pesë herë.
- **Lambert:** problem që gjen orbitën/vektorët e shpejtësisë për dy pozicione dhe një kohë fluturimi.
- **MILP:** optimizim linear me disa variabla të detyruara të jenë integer/binarë.
- **DP:** programim dinamik; ruan zgjidhjet më të mira të nënproblemeve.
- **Incumbent:** zgjidhja më e mirë e vlefshme e njohur deri tani.

## 8. Përgatitja para mbrojtjes

1. Ekzekuto `python validate_solution.py` dhe shpjego një rresht normal dhe një rresht `EXCEPTION`.
2. Mëso formulën e kromozomit `3N-2`, objektivin dhe katër llojet e kufizimeve.
3. Shpjego me fjalët e tua pse grafi është i drejtuar dhe pse kostoja varet nga koha.
4. Shpjego ndryshimin mes MILP-së për renditje fillestare dhe DP-së për orarin kohor.
5. Thuaj qartë çfarë provon validimi dhe pse nuk pretendon optimum global.
6. Provo t'u përgjigjesh pyetjeve 6, 9, 11, 14 dhe 20 pa lexuar përgjigjet.

### Përgjigjja 1-minutëshe

“Projekti im zgjidh një problem të tipit TSP ku kostoja e harkut ndryshon me kohën. Kromozomi përmban renditjen e 49 domateve dhe 48 kohë nisjeje e fluturimi. Përdor matricat si sugjerime, një MILP për renditje fillestare, riparim të harqeve me llogaritje Lambert, dekodim permutimi dhe simulated annealing për të provuar renditje të reja. Për një renditje, programimi dinamik mban kohën më të hershme sipas numrit të exception-eve. Në fund çdo transferim rikontrollohet me funksionin zyrtar. Zgjidhja aktuale përfundon në 166.114706 ditë dhe është e vlefshme; metoda është heuristike, ndaj nuk pretendoj se kam provuar optimumin global.”