/*********************************************
 * OPL 22.1.2.0 Model
 * Author: Maciek
 * Creation Date: 1 cze 2026 at 16:59:46
 *********************************************/

 // ==========================================
// PRZEŁĄCZNIK Z PLIKU .dat
// ==========================================
int isRobust = ...; // 0 - nominalny, 1 - odporny

// ==========================================
// PARAMETRY I SYMULACJA DANYCH
// ==========================================
int N = 8;
int T = 10;
range Nodes = 1..N;
range Periods = 1..T;

float coordsX[Nodes] = [0.12, 0.55, 0.89, 0.23, 0.78, 0.34, 0.67, 0.45];
float coordsY[Nodes] = [0.21, 0.88, 0.15, 0.92, 0.51, 0.38, 0.74, 0.66];
float d[i in Nodes][j in Nodes] = sqrt((coordsX[i]-coordsX[j])^2 + (coordsY[i]-coordsY[j])^2);
float D[i in Nodes][t in Periods] = 17500 + ((i * t * 137) % 5000);

float eta = 1.0;        
float C0 = 0.1;         
float c = 0.1;          
float K = 50000.0;      
float M = N * 25000.0 * 2.0; 
float gamma = 0.15;     

float eps[t in Periods] = (t == 1) ? gamma : 0;
execute OBLICZ_EPSILON {
  for(var t=2; t<=T; t++) {
    eps[t] = gamma + (1.0 - gamma) * eps[t-1];
  }
}

// ==========================================
// ZMIENNE DECYZYJNE
// ==========================================
dvar boolean I[Nodes];                                
dvar float+ Z0[Nodes];                                
dvar float+ Z[Nodes][Periods];                        
dvar float+ X[Nodes][Nodes][Periods] in 0.0 .. 1.0;   
dvar float tau;                                       

// ==========================================
// FUNKCJA CELU I OGRANICZENIA
// ==========================================
maximize tau;

subject to {
  
  // 1. Zysk (Dwie wersje zależne od przełącznika isRobust)
  if (isRobust == 1) {
    ct_Zysk_Robust:
      sum(i in Nodes, j in Nodes, t in Periods) (eta - d[i][j]) * D[j][t] * (1 - eps[t]) * X[i][j][t]
      - sum(i in Nodes, t in Periods) c * Z[i][t]
      - sum(i in Nodes) (C0 * Z0[i] + K * I[i]) >= tau;
  } else {
    ct_Zysk_Nominal:
      sum(i in Nodes, j in Nodes, t in Periods) (eta - d[i][j]) * D[j][t] * X[i][j][t]
      - sum(i in Nodes, t in Periods) c * Z[i][t]
      - sum(i in Nodes) (C0 * Z0[i] + K * I[i]) >= tau;
  }

  // 2. Pojemność buforowa (Dwie wersje zależne od przełącznika isRobust)
  forall(i in Nodes, t in Periods) {
    if (isRobust == 1) {
      ct_Pojemnosc_Robust:
        sum(j in Nodes) D[j][t] * (1 + eps[t]) * X[i][j][t] <= Z[i][t];
    } else {
      ct_Pojemnosc_Nominal:
        sum(j in Nodes) D[j][t] * X[i][j][t] <= Z[i][t];
    }
  }

  // 3. Pozostałe, niezmienne ograniczenia geologiczne/sieciowe
  forall(j in Nodes, t in Periods)
    ct_PopytMax: sum(i in Nodes) X[i][j][t] <= 1.0;

  forall(i in Nodes)
    ct_OtwarcieFabryki: Z0[i] <= M * I[i];

  forall(i in Nodes, t in Periods)
    ct_LimitProdukcji: Z[i][t] <= Z0[i];
}