#include <ilcplex/ilocplex.h>
#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <iomanip>

using namespace std;

int main() {
    // Ustawienia symulacji (sekcja 4.1 z artykułu)
    int N = 8; // Liczba potencjalnych lokalizacji i klientów  - zmniejszona z 15 na 8 przez ograniczenia Community Edition
    int T = 10; // Liczba okresów (np. miesięcy) - zmniejszona z 20 na 10 przez ograniczenia Community Edition

    // 1. GENEROWANIE DANYCH 
    mt19937 rng(42); // Ziarno losowości, żeby wyniki przy każdym uruchomieniu były takie same
    uniform_real_distribution<double> dist_pos(0.0, 1.0);
    uniform_real_distribution<double> dist_dem(17500.0, 22500.0);

    // Losowanie współrzędnych X,Y dla 15 węzłów na mapie 1x1
    vector<pair<double, double>> coords(N);
    for (int i = 0; i < N; ++i) coords[i] = {dist_pos(rng), dist_pos(rng)};

    // Obliczanie odległości euklidesowych między węzłami (koszt transportu d_ij)
    vector<vector<double>> d(N, vector<double>(N));
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            d[i][j] = sqrt(pow(coords[i].first - coords[j].first, 2) + pow(coords[i].second - coords[j].second, 2));
        }
    }

    // Losowanie popytu dla każdego węzła w każdym z 20 okresów
    vector<vector<double>> D(N, vector<double>(T));
    for (int j = 0; j < N; ++j) {
        for (int t = 0; t < T; ++t) D[j][t] = dist_dem(rng);
    }

    // Parametry ekonomiczne
    double eta = 1.0;         // Przychód za jednostkę
    double C0 = 0.1;          // Koszt budowy jednostki pojemności (Capacity)
    double c = 0.1;           // Koszt wyprodukowania jednej jednostki towaru
    double K = 50000.0;       // Jednorazowy koszt otwarcia fabryki w danym węźle
    // Duże M do ograniczeń pojemności (wystarczy ułamek większy niż największy możliwy popyt całkowity)
    double M = 15 * 25000.0;  

    IloEnv env;
    try {
        IloModel model(env);

        // 2. ZMIENNE DECYZYJNE
        IloNumVarArray I(env, N, 0, 1, ILOBOOL);             // I_i: Czy otworzyć fabrykę 'i'
        IloNumVarArray Z0(env, N, 0, IloInfinity, ILOFLOAT); // Z_{i0}: Stała pojemność fabryki 'i'
        
        // Z_{it}: Produkcja w fabryce 'i' w okresie 't'
        IloArray<IloNumVarArray> Z(env, N);
        for(int i = 0; i < N; ++i) Z[i] = IloNumVarArray(env, T, 0, IloInfinity, ILOFLOAT);

        // X_{ijt}: Ułamek popytu klienta 'j' zaspokojony przez fabrykę 'i' w okresie 't'
        IloArray<IloArray<IloNumVarArray>> X(env, N);
        for(int i = 0; i < N; ++i) {
            X[i] = IloArray<IloNumVarArray>(env, N);
            for(int j = 0; j < N; ++j) {
                X[i][j] = IloNumVarArray(env, T, 0.0, 1.0, ILOFLOAT);
            }
        }

        IloNumVar tau(env, -IloInfinity, IloInfinity, ILOFLOAT); // Całkowity zysk

        // 3. FUNKCJA CELU
        model.add(IloMaximize(env, tau));

        // 4. OGRANICZENIA MATEMATYCZNE
        
        // (7a) Zysk = Przychody po potrąceniu logistyki - Koszt Produkcji - Koszty Stałe (Budowa i Pojemność)
        IloExpr revenue(env), prodCost(env), fixedCost(env);
        for(int i=0; i<N; ++i) {
            fixedCost += C0 * Z0[i] + K * I[i];
            for(int t=0; t<T; ++t) {
                prodCost += c * Z[i][t];
                for(int j=0; j<N; ++j) {
                    revenue += (eta - d[i][j]) * D[j][t] * X[i][j][t];
                }
            }
        }
        model.add(revenue - prodCost - fixedCost >= tau);
        revenue.end(); prodCost.end(); fixedCost.end();

        // (7b) Fabryka nie może wysłać więcej towaru niż fizycznie wyprodukowała
        for(int i=0; i<N; ++i) {
            for(int t=0; t<T; ++t) {
                IloExpr served(env);
                for(int j=0; j<N; ++j) served += D[j][t] * X[i][j][t];
                model.add(served <= Z[i][t]);
                served.end();
            }
        }

        // (7c) Klient nie może otrzymać więcej niż 100% swojego zapotrzebowania
        for(int j=0; j<N; ++j) {
            for(int t=0; t<T; ++t) {
                IloExpr frac(env);
                for(int i=0; i<N; ++i) frac += X[i][j][t];
                model.add(frac <= 1.0);
                frac.end();
            }
        }

        // (7d) Zdolność produkcyjną zyskujemy TYLKO wtedy, gdy zapłacimy koszt otwarcia fabryki (Big-M)
        for(int i=0; i<N; ++i) model.add(Z0[i] <= M * I[i]);

        // (7e) Miesięczna produkcja jest blokowana przez maksymalną wybudowaną pojemność
        for(int i=0; i<N; ++i) {
            for(int t=0; t<T; ++t) model.add(Z[i][t] <= Z0[i]);
        }

        // 5. URUCHOMIENIE SILNIKA CPLEX
        IloCplex cplex(model);
        cplex.setOut(env.getNullStream()); // Ukrywa standardowe, długie logi cplexa

        cout << "Rozwiazywanie Modelu Nominalnego (zajmie chwile)..." << endl;
        if (cplex.solve()) {
            cout << "\n=== ROZWIAZANIE MODELU NOMINALNEGO ===" << endl;
            cout << "Calkowity zysk (tau): " << fixed << setprecision(2) << cplex.getObjValue() << endl;
            
            int otwarte = 0;
            for(int i=0; i<N; ++i) {
                if (cplex.getValue(I[i]) > 0.5) { // Sprawdzenie zmiennej binarnej
                    otwarte++;
                    cout << "Fabryka " << setw(2) << i 
                         << " | Otwarta | Pojemnosc MAX: " << setw(8) << cplex.getValue(Z0[i]) << endl;
                }
            }
            cout << "Laczna liczba otwartych fabryk: " << otwarte << " (na " << N << " mozliwych)" << endl;
        } else {
            cout << "Brak rozwiazania optymalnego." << endl;
        }

    } catch (IloException& e) {
        cerr << "Blad CPLEX: " << e.getMessage() << endl;
    }

    env.end();
    return 0;
}