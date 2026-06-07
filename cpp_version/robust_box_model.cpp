#include <ilcplex/ilocplex.h>
#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <iomanip>

using namespace std;

int main() {
    // Ustawienia symulacji (skala pomniejszona, aby ominąć limit CPLEX Community)
    int N = 8; 
    int T = 10; 

    // 1. GENEROWANIE DANYCH 
    mt19937 rng(42); 
    uniform_real_distribution<double> dist_pos(0.0, 1.0);
    uniform_real_distribution<double> dist_dem(17500.0, 22500.0);

    vector<pair<double, double>> coords(N);
    for (int i = 0; i < N; ++i) coords[i] = {dist_pos(rng), dist_pos(rng)};

    vector<vector<double>> d(N, vector<double>(N));
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            d[i][j] = sqrt(pow(coords[i].first - coords[j].first, 2) + pow(coords[i].second - coords[j].second, 2));
        }
    }

    vector<vector<double>> D(N, vector<double>(T));
    for (int j = 0; j < N; ++j) {
        for (int t = 0; t < T; ++t) D[j][t] = dist_dem(rng);
    }

    // --- NOWOŚĆ: Obliczanie marginesu błędu popytu (epsilon) z upływem czasu ---
    double gamma = 0.15; // Podstawowy błąd 15% według artykułu
    vector<double> eps(T);
    eps[0] = gamma; 
    for(int t = 1; t < T; ++t) {
        eps[t] = gamma + (1.0 - gamma) * eps[t-1]; // Błąd rośnie z każdym okresem
    }

    double eta = 1.0;         
    double C0 = 0.1;          
    double c = 0.1;           
    double K = 50000.0;       
    double M = N * 25000.0 * 2.0;  // Zwiększone dla bezpieczeństwa ze względu na skoki popytu

    IloEnv env;
    try {
        IloModel model(env);

        IloNumVarArray I(env, N, 0, 1, ILOBOOL);             
        IloNumVarArray Z0(env, N, 0, IloInfinity, ILOFLOAT); 
        
        IloArray<IloNumVarArray> Z(env, N);
        for(int i = 0; i < N; ++i) Z[i] = IloNumVarArray(env, T, 0, IloInfinity, ILOFLOAT);

        IloArray<IloArray<IloNumVarArray>> X(env, N);
        for(int i = 0; i < N; ++i) {
            X[i] = IloArray<IloNumVarArray>(env, N);
            for(int j = 0; j < N; ++j) {
                X[i][j] = IloNumVarArray(env, T, 0.0, 1.0, ILOFLOAT);
            }
        }

        IloNumVar tau(env, -IloInfinity, IloInfinity, ILOFLOAT); 

        model.add(IloMaximize(env, tau));

        // --- ZMIANA: Równanie 9 z artykułu (Zabezpieczenie przed spadkiem przychodów) ---
        IloExpr revenue(env), prodCost(env), fixedCost(env);
        for(int i=0; i<N; ++i) {
            fixedCost += C0 * Z0[i] + K * I[i];
            for(int t=0; t<T; ++t) {
                prodCost += c * Z[i][t];
                for(int j=0; j<N; ++j) {
                    // Zakładamy PESYMISTYCZNIE, że popyt będzie MNIEJSZY o epsilon
                    revenue += (eta - d[i][j]) * D[j][t] * (1.0 - eps[t]) * X[i][j][t];
                }
            }
        }
        model.add(revenue - prodCost - fixedCost >= tau);
        revenue.end(); prodCost.end(); fixedCost.end();

        // --- ZMIANA: Równanie 10 z artykułu (Zabezpieczenie przed skokiem popytu) ---
        for(int i=0; i<N; ++i) {
            for(int t=0; t<T; ++t) {
                IloExpr served(env);
                // Zakładamy PESYMISTYCZNIE, że fabryka będzie musiała obsłużyć WIĘKSZY popyt o epsilon
                for(int j=0; j<N; ++j) served += D[j][t] * (1.0 + eps[t]) * X[i][j][t];
                model.add(served <= Z[i][t]);
                served.end();
            }
        }

        for(int j=0; j<N; ++j) {
            for(int t=0; t<T; ++t) {
                IloExpr frac(env);
                for(int i=0; i<N; ++i) frac += X[i][j][t];
                model.add(frac <= 1.0);
                frac.end();
            }
        }

        for(int i=0; i<N; ++i) model.add(Z0[i] <= M * I[i]);

        for(int i=0; i<N; ++i) {
            for(int t=0; t<T; ++t) model.add(Z[i][t] <= Z0[i]);
        }

        IloCplex cplex(model);
        cplex.setOut(env.getNullStream()); 

        cout << "Rozwiazywanie Modelu ODPORNEGO (Robust Box Uncertainty)..." << endl;
        if (cplex.solve()) {
            cout << "\n=== ROZWIAZANIE MODELU ODPORNEGO ===" << endl;
            cout << "Gwarantowany zysk (tau): " << fixed << setprecision(2) << cplex.getObjValue() << endl;
            
            int otwarte = 0;
            for(int i=0; i<N; ++i) {
                if (cplex.getValue(I[i]) > 0.5) { 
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