# Optymalizacja Odporna w Problemie Lokalizacji Fabryk (Robust Facility Location) 

Niniejsze repozytorium zawiera implementację oraz analizę porównawczą problemu lokalizacji fabryk (Facility Location Problem) w warunkach niepewności rynkowej. 

Projekt bazuje na artykule naukowym: *"Facility Location: A Robust Optimization Approach"* (O. Baron, J. Milner, H. Naseraldin, Production and Operations Management, 2011). https://www-2.rotman.utoronto.ca/opher.baron/files/A11_POM11RobsutFacillityLocation.pdf

Rozwiązano dwa warianty problemu przy użyciu języka:
1. **Model Nominalny (Zdeterminowany):** Zakładający idealną wiedzę o przyszłym popycie.
2. **Model Odporny (Robust - Box Uncertainty):** Uodporniony na najgorsze możliwe scenariusze wahań popytu.
Każdy z powyższych wariantów został zaimplementowany przy użyciu dwóch profesjonalnych środowisk:
1. **Niskopoziomowego API w C++** z wykorzystaniem biblioteki **IBM ILOG CPLEX (Concert Technology)**.
2. **Wysokopoziomowego języka modelowania OPL** w środowisku **IBM ILOG CPLEX Optimization Studio**.
---

##  Opis Problemu i Założenia
Firma planuje otworzyć sieć fabryk, aby zaspokoić popyt klientów w określonym horyzoncie czasowym (okresy $t$). 
W ramach problemu rozpatrywane są dwa poziomy decyzyjne:
1. **Decyzje strategiczne:** (Gdzie wybudować fabrykę i jak dużą pojemność maksymalną w niej zainstalować) - podejmowane tylko raz, na początku planowania.
2. **Decyzje operacyjne:** (Ile produkować i komu dostarczyć towar) - podejmowane elastycznie w każdym miesiącu w odpowiedzi na popyt.

**Koszty i Przychody:**
* Stały koszt otwarcia fabryki ($K = 50,000$).
* Koszt wybudowania jednostki pojemności MAX ($C_0 = 0.1$).
* Koszt wyprodukowania jednostki towaru ($c = 0.1$).
* Przychód ze sprzedaży uzależniony od odległości od klienta (bazowo $\eta = 1.0$).

*Uwaga techniczna: Z uwagi na twarde limity darmowej licencji CPLEX Community Edition (max 1000 zmiennych), oryginalna skala problemu została pomniejszona z $N=15$ węzłów i $T=20$ okresów do $N=8$ i $T=10$.*

---

##  Podejścia Modelowe

### 1. Model Nominalny (Base Case)
Zakłada, że prognozy popytu są w 100% trafne. 
Funkcja celu maksymalizuje zysk:
$$\text{Zysk} = \text{Przychody} - \text{Koszty Produkcji} - \text{Koszty Stałe (Otwarcie i Pojemność)}$$

### 2. Model Odporny (Box Uncertainty)
W rzeczywistości popyt obarczony jest błędem prognozy $\epsilon_t$, który rośnie w czasie. Optymalizacja odporna typu "Box" zakłada scenariusz najgorszy z możliwych (Worst-Case):
* **Zabezpieczenie przychodów:** Zakładamy pesymistycznie, że realny popyt będzie mniejszy o błąd prognozy: $D \cdot (1 - \epsilon_t)$. Generuje to najniższy gwarantowany przychód.
* **Zabezpieczenie pojemności:** Zakładamy pesymistycznie, że popyt może nagle wystrzelić w górę: $D \cdot (1 + \epsilon_t)$. Zmusza to algorytm do budowy większych, droższych fabryk pełniących rolę buforów bezpieczeństwa.

---

## Wyniki i Analiza Biznesowa (Case Study)

Poniżej przedstawiono porównanie rozwiązań wygenerowanych przez silnik CPLEX dla obu wariantów modelu.

### Wynik Modelu Nominalnego:
* **Zysk (Oczekiwany):** $1,065,440.98
* **Otwarte Fabryki:** 4 (Fabryka 1, 3, 4, 6)
* **Średnia pojemność fabryki:** ~42,000 jednostek

### Wynik Modelu Odpornego (Robust):
* **Zysk (Gwarantowany minimum):** $190,639.26
* **Otwarte Fabryki:** 3 (Fabryka 0, 1, 4)
* **Pojemności fabryk:** 122,790 (F0), 67,343 (F1), 70,517 (F4).

### Wnioski Główne (Zgodne z teorią badawczą):
1. **Zmniejszenie liczby fabryk z 4 do 3:** Model odporny spodziewa się spadku przychodów wariancji rynkowych. Aby zminimalizować ryzyko strat, algorytm unika płacenia stałego kosztu ($50,000) za kolejną fabrykę, decydując się na centralizację produkcji.
2. **Budowa potężnych buforów:** Mimo mniejszej liczby placówek, ich pojemności drastycznie wzrosły (z ~42k aż do 122k jednostek!). Optymalizacja "Box Uncertainty" uodparnia sieć dostaw na gwałtowne skoki zapotrzebowania, aby uchronić łańcuch przed załamaniem.
3. **Gwarantowany Zysk (Worst-Case):** Spadek zysku z 1 mln do 190 tys. USD nie oznacza rzeczywistej straty firmy. Jest to twarda, matematyczna gwarancja, że nawet przy wystąpieniu najbardziej katastrofalnego układu wahań rynkowych, łańcuch dostaw wciąż wygeneruje dodatni wynik finansowy.

---

##  Implementacja w CPLEX Studio (Język OPL)

Poza implementacją w języku C++, projekt został przeniesiony do języka OPL. 
Cała logika matematyczna znajduje się w **jednym, spójnym pliku modelu (`.mod`)**, a przełączanie między Modelem Nominalnym a Odpornym odbywa się wyłącznie poprzez zmianę binarnego parametru konfiguracyjnego `isRobust` dostarczanego w oddzielnych plikach z danymi (`.dat`). Eliminuje to duplikację kodu i znacząco ułatwia analizę wrażliwości.

---

##  Struktura Repozytorium
* `/cpp_version`: Zawiera pliki `nominal_model.cpp` oraz `robust_box_model.cpp` wykorzystujące API C++ CPLEX. Dołączono plik `tasks.json` do kompilacji za pomocą MSVC na systemie Windows.
* `/opl_version`: Zawiera pliki `.mod` i `.dat` gotowe do uruchomienia bezpośrednio w środowisku IBM ILOG CPLEX Optimization Studio (z użyciem konfiguracji uruchomieniowych).

##  Kompilacja i Uruchomienie (Windows)

### Wersja C++ (Windows)
Z racji wykorzystania biblioteki CPLEX w wersji pod Microsoft Visual C++, projekt należy kompilować w architekturze 64-bitowej.
1. Otwórz folder projektu.
2. Skompiluj plik `.cpp`, aby wygenerować plik wykonywalny `.exe`.
3. Uruchom program we wbudowanym terminalu VS Code wpisując: `.\main.exe`

### Wersja OPL (CPLEX Studio)
1. Otwórz projekt w IDE **IBM ILOG CPLEX Optimization Studio**.
2. W drzewie projektu rozwiń folder *Run Configurations*.
3. Kliknij prawym przyciskiem myszy na interesującą Cię konfigurację (np. `Model_Nominalny` lub `Model_Odporny`) i wybierz **Run**. Wyniki oraz wizualizacja zmiennych decyzyjnych pojawią się w zakładce *Problem Browser*.