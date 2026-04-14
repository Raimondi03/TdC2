# Documentazione Dettagliata delle Verifiche Strutturali

## Indice

1. [Proprietà dei materiali](#1-proprietà-dei-materiali)
   - 1.1 [Calcestruzzo (CLS)](#11-calcestruzzo-cls)
   - 1.2 [Acciaio da armatura (ACC)](#12-acciaio-da-armatura-acc)
2. [Calcolo del copriferro nominale](#2-calcolo-del-copriferro-nominale)
3. [Calcolo dell'altezza utile](#3-calcolo-dellaltezza-utile)
4. [Verifica a taglio senza armatura trasversale](#4-verifica-a-taglio-senza-armatura-trasversale)
5. [Verifica a pressoflessione deviata (Dominio M-N)](#5-verifica-a-pressoflessione-deviata-dominio-m-n)
   - 5.1 [Legame costitutivo del calcestruzzo](#51-legame-costitutivo-del-calcestruzzo)
   - 5.2 [Legame costitutivo dell'acciaio](#52-legame-costitutivo-dellacciaio)
   - 5.3 [Discretizzazione della sezione a fibre](#53-discretizzazione-della-sezione-a-fibre)
   - 5.4 [Integrazione degli sforzi](#54-integrazione-degli-sforzi)
   - 5.5 [Ricerca dell'equilibrio e momento resistente](#55-ricerca-dellequilibrio-e-momento-resistente)
   - 5.6 [Verifica finale](#56-verifica-finale)
6. [Verifica a fessurazione](#6-verifica-a-fessurazione)
7. [Analisi del solaio piastra (Metodo di Levy)](#7-analisi-del-solaio-piastra-metodo-di-levy)
   - 7.1 [Rigidezza flessionale della piastra](#71-rigidezza-flessionale-della-piastra)
   - 7.2 [Soluzione in serie trigonometriche (Levy)](#72-soluzione-in-serie-trigonometriche-levy)
   - 7.3 [Calcolo delle sollecitazioni interne](#73-calcolo-delle-sollecitazioni-interne)
   - 7.4 [Dimensionamento armature con metodo elastico](#74-dimensionamento-armature-con-metodo-elastico)
   - 7.5 [Dimensionamento armature con metodo Wood-Armer](#75-dimensionamento-armature-con-metodo-wood-armer)

---

## 1. Proprietà dei materiali

**File:** `Materiale.py`

### 1.1 Calcestruzzo (CLS)

**Riferimenti normativi:** EN 1992-1-1 §3.1 / NTC2018 §4.1.2 / Tab. 4.1.I

#### Passo 1 — Resistenze caratteristiche e medie

A partire dalla classe di resistenza (es. `C32/40`), si estraggono:

| Grandezza | Formula | Rif. normativo |
|-----------|---------|----------------|
| f_ck | Valore caratteristico cilindrico (primo numero della classe) | EN 1992-1-1 Tab. 3.1 |
| f_cm | f_cm = f_ck + 8 [MPa] | EN 1992-1-1 §3.1.2, Tab. 3.1 |

```python
# Materiale.py — CLS.__init__
self.f_ck = float(self.name.split('/')[0][1:])   # es. "C32/40" → 32.0
self.f_cm = self.f_ck + 8                         # 32 + 8 = 40 MPa
```

#### Passo 2 — Coefficienti parziali di sicurezza

| Grandezza | Valore | Rif. normativo |
|-----------|--------|----------------|
| gamma_c | 1.5 | EN 1992-1-1 §2.4.2.4, Tab. 2.1N |
| alpha_cc | 0.85 | EN 1992-1-1 §3.1.6(1), NTC2018 §4.1.2.1.1 |
| v (Poisson) | 0.15 | EN 1992-1-1 §3.1.3(4) |

```python
# Materiale.py — CLS.__init__
self.gamma_c = 1.5
self.alpha_cc = 0.85
self.v = 0.15
```

#### Passo 3 — Modulo elastico medio

**Formula (EN 1992-1-1 §3.1.3, Eq. 3.5):**

```
E_cm = 22000 * (f_cm / 10)^0.3   [MPa]
```

```python
# Materiale.py — CLS.E_cm()
def E_cm(self) -> float:
    return 22000 * (self.f_cm / 10) ** 0.3
```

Per C32/40: E_cm = 22000 * (40/10)^0.3 = 33346 MPa

#### Passo 4 — Resistenza di progetto a compressione

**Formula (EN 1992-1-1 §3.1.6, Eq. 3.15):**

```
f_cd = (alpha_cc * f_ck) / gamma_c
```

```python
# Materiale.py — CLS.f_cd()
def f_cd(self) -> float:
    return (self.alpha_cc * self.f_ck) / self.gamma_c
```

Per C32/40: f_cd = (0.85 * 32) / 1.5 = 18.13 MPa

#### Passo 5 — Resistenza media a trazione

**Formula (EN 1992-1-1 §3.1.2, Tab. 3.1):**

```
Per f_ck <= 50 MPa:   f_ctm = 0.30 * f_ck^(2/3)
Per f_ck >  50 MPa:   f_ctm = 2.12 * ln(1 + f_cm/10)
```

```python
# Materiale.py — CLS.f_ctm()
def f_ctm(self) -> float:
    if self.f_ck <= 50:
        return 0.30 * (self.f_ck ** (2 / 3))
    else:
        return 2.12 * np.log(1 + self.f_cm / 10)
```

Per C32/40: f_ctm = 0.30 * 32^(2/3) = 3.02 MPa

#### Passo 6 — Resistenza di progetto a trazione

**Formula (EN 1992-1-1 §3.1.6(2)):**

```
f_ctd = f_ctm / gamma_c
```

```python
# Materiale.py — CLS.f_ctd()
def f_ctd(self) -> float:
    return self.f_ctm() / self.gamma_c
```

#### Passo 7 — Frattili della resistenza a trazione

**Formula (EN 1992-1-1 Tab. 3.1):**

```
f_ctk,0.05 = 0.70 * f_ctm     (frattile 5%)
f_ctk,0.95 = 1.30 * f_ctm     (frattile 95%)
```

```python
# Materiale.py — CLS.f_ctm_percentile()
def f_ctm_percentile(self, percentile: float) -> float:
    if percentile == 5:
        return self.f_ctm() * 0.70
    elif percentile == 95:
        return self.f_ctm() * 1.30
```

#### Passo 8 — Legame costitutivo (deformazioni limite)

**Riferimento:** NTC2018 §4.1.2.1.2.1

```
Per f_ck <= 50 MPa:
    epsilon_c2  = 2.0 ‰
    epsilon_cu2 = 3.5 ‰

Per f_ck > 50 MPa:
    epsilon_cu2 = 2.6 ‰ + 3.5 ‰ * ((90 - f_ck) / 100)^4
    epsilon_c2  = 0.2 * f_ck  (in ‰)
```

```python
# Materiale.py — CLS.LegameCostitutivo()
def LegameCostitutivo(self):
    if self.f_ck <= 50:
        return 2.0e-3, 3.5e-3
    else:
        eps_cu = 2.6e-3 + 3.5e-3 * ((90 - self.f_ck) / 100) ** 4
        eps_c2 = 0.2 * self.f_ck
        return eps_c2, eps_cu
```

---

### 1.2 Acciaio da armatura (ACC)

**Riferimenti normativi:** NTC2018 §11.3.2 / EN 1992-1-1 §3.2

#### Passo 1 — Resistenza caratteristica allo snervamento

Dalla classe dell'acciaio (es. `B450C`) si estrae f_yk:

```python
# Materiale.py — ACC.__init__
self.f_yk = float(''.join(filter(str.isdigit, self.name)))  # "B450C" → 450
```

#### Passo 2 — Parametri meccanici

| Grandezza | Valore | Rif. normativo |
|-----------|--------|----------------|
| gamma_s | 1.15 | EN 1992-1-1 §2.4.2.4, Tab. 2.1N |
| E_s | 200000 MPa | NTC2018 §11.3.2.1 |
| epsilon_su | 0.04 (4%) | NTC2018 §11.3.2.1 |

```python
# Materiale.py — ACC.__init__
self.gamma_s = 1.15
self.E_s = 200000.0
self.eps_su = 0.04
```

#### Passo 3 — Resistenza di progetto allo snervamento

**Formula (EN 1992-1-1 §3.2.7, Eq. 3.18):**

```
f_yd = f_yk / gamma_s
```

```python
# Materiale.py — ACC.f_yd()
def f_yd(self) -> float:
    return self.f_yk / self.gamma_s
```

Per B450C: f_yd = 450 / 1.15 = 391.30 MPa

#### Passo 4 — Deformazione di snervamento

**Formula:**

```
epsilon_yd = f_yd / E_s
```

```python
# Materiale.py — ACC.eps_yd()
def eps_yd(self) -> float:
    return self.f_yd() / self.E_s
```

Per B450C: epsilon_yd = 391.30 / 200000 = 1.957 * 10^-3

---

## 2. Calcolo del copriferro nominale

**File:** `Copriferro.py`
**Riferimenti normativi:** EN 1992-1-1 §4.4.1 / NTC2018 §4.1.6.1.3

Il copriferro nominale c_nom protegge le armature dalla corrosione e garantisce l'aderenza con il calcestruzzo. Si calcola in quattro passi.

### Passo 1 — Copriferro minimo per aderenza (c_min,b)

**Formula (EN 1992-1-1 §4.4.1.2(3)):**

```
Per barre isolate:     c_min,b = phi
Per barre in fascio:   c_min,b = phi * sqrt(nB)    (con cap a 55 mm)
Se d_max_inerti > 32:  c_min,b += 5 mm
```

dove:
- `phi` = diametro della barra (mm)
- `nB` = numero di barre nel fascio

```python
# Copriferro.py — CalcoloCopriferro.C_min_b()
def C_min_b(self) -> float:
    phi_n = self.phi if self.disp_barre == "isolate" else self.phi * self.nB ** 0.5
    if phi_n > 55.0:
        phi_n = 55.0
    if self.dim_max_inerti > 32.0:
        phi_n += 5.0
    return phi_n
```

Con i dati di progetto (phi=20, barre isolate, d_max=32): c_min,b = 20 mm

### Passo 2 — Copriferro minimo per durabilità (c_min,dur)

**Tabella (EN 1992-1-1 Tab. 4.4N / NTC2018 Tab. C4.1.IV):**

Il valore si legge dalla tabella incrociando la **Classe Strutturale** (S1-S6) con la **Classe di Esposizione** (X0, XC1, XC2/XC3, XC4, XD1/XS1, XD2/XS2, XD3/XS3).

```python
# Copriferro.py — CalcoloCopriferro.C_min_dur()
TABLE = {
    "S1": {"X0": 10, "XC1": 10, "XC2/XC3": 10, ...},
    "S2": {"X0": 10, "XC1": 10, "XC2/XC3": 15, ...},
    "S3": {"X0": 10, "XC1": 10, "XC2/XC3": 20, ...},
    "S4": {"X0": 10, "XC1": 15, "XC2/XC3": 25, ...},
    "S5": {"X0": 15, "XC1": 20, "XC2/XC3": 30, ...},
    "S6": {"X0": 20, "XC1": 25, "XC2/XC3": 35, ...},
}
```

Con i dati di progetto (Classe Strutturale S4, Classe Esposizione XC3): c_min,dur = 25 mm

### Passo 3 — Copriferro minimo complessivo

**Formula (EN 1992-1-1 §4.4.1.2, Eq. 4.2):**

```
c_hat = c_min,dur + Delta_c,dur,gamma - Delta_c,dur,st - Delta_c,dur,add

c_min = max(c_min,b,  c_hat,  10 mm)
```

dove:
- `Delta_c,dur,gamma` = margine di sicurezza aggiuntivo (default 0)
- `Delta_c,dur,st` = riduzione per acciaio inossidabile (default 0)
- `Delta_c,dur,add` = riduzione per protezione aggiuntiva (default 0)

```python
# Copriferro.py — CalcoloCopriferro.Copriferro_Minimo()
def Copriferro_Minimo(self) -> float:
    C_hat = self.C_min_dur() + self.C_dur_gamma - self.C_dur_st - self.C_dur_add
    return max(self.C_min_b(), C_hat, 10.0)
```

Con i dati di progetto: c_min = max(20, 25+0-0-0, 10) = 25 mm

### Passo 4 — Copriferro nominale

**Formula (EN 1992-1-1 §4.4.1.1, Eq. 4.1):**

```
c_nom = c_min + Delta_c,dev
```

dove `Delta_c,dev` = deviazione di posa in opera (tipicamente 10 mm).

```python
# Copriferro.py — CalcoloCopriferro.get_Copriferro()
def get_Copriferro(self) -> float:
    return self.Copriferro_Minimo() + self.Copriferro_Deviazione
```

Con i dati di progetto: c_nom = 25 + 10 = **35 mm**

---

## 3. Calcolo dell'altezza utile

**File:** `Elemento.py`
**Riferimento normativo:** EN 1992-1-1 §6.2.2 (definizione di d)

L'altezza utile `d` è la distanza dal bordo compresso della sezione al baricentro dell'armatura tesa.

### Per travi e pilastri

**Formula:**

```
d = h - c_nom - phi_staffe - phi_long / 2
```

dove:
- `h` = altezza totale della sezione (mm)
- `c_nom` = copriferro nominale (mm)
- `phi_staffe` = diametro delle staffe (mm)
- `phi_long` = diametro delle barre longitudinali (mm)

```python
# Elemento.py — ElementoStrutturale.__init__
self.d = h - progetto.c_nom - phi_staffe - phi_long / 2
```

Esempio Pilastro P1 (h=500, c_nom=35, phi_st=8, phi_long=20):
d = 500 - 35 - 8 - 20/2 = **447 mm**

### Per solai piastra

**Formula:**

```
d = t - h1/2 - h2/2
```

dove:
- `t` = spessore del solaio (mm)
- `h1` = copriferro inferiore (mm), default = c_nom
- `h2` = copriferro superiore (mm), default = c_nom

```python
# Elemento.py — SolaioElemento.__init__
self.d = t - h1 / 2 - h2 / 2
```

Esempio Solaio S1 (t=150, h1=h2=c_nom=35):
d = 150 - 35/2 - 35/2 = **115 mm**

---

## 4. Verifica a taglio senza armatura trasversale

**File:** `Verifica.py` — metodo `taglio()`
**Riferimenti normativi:** NTC2018 §4.1.2.1.3.1 / EN 1992-1-1 §6.2.2

Questa verifica determina se la sezione in calcestruzzo armato resiste al taglio *senza* bisogno di armatura trasversale (staffe). Si confronta il taglio agente V_Ed con la resistenza a taglio V_Rd,c.

### Passo 1 — Lettura dei dati dall'elemento

```python
# Verifica.py — taglio()
b_w   = elemento.b_w       # larghezza dell'anima (mm)
d     = elemento.d          # altezza utile (mm)
A_s   = elemento.A_s        # armatura longitudinale tesa (mm²)
f_ck  = elemento.cls.f_ck   # resistenza caratteristica cls (MPa)
gamma_c = elemento.cls.gamma_c  # coeff. parziale calcestruzzo
b     = elemento.b           # larghezza sezione (mm)
```

### Passo 2 — Conversione sollecitazioni

Le sollecitazioni sono memorizzate nell'elemento come `[N_kN, V_kN, M_kNm]`.

```python
N_Ed = abs(elemento.sollecitazioni[0]) * 1000   # kN → N (sforzo normale)
V_Ed = abs(elemento.sollecitazioni[1])           # kN (taglio agente)
```

### Passo 3 — Coefficiente k

**Formula (EN 1992-1-1 §6.2.2, Eq. 6.3N):**

```
k = min(1 + sqrt(200 / d),  2.0)
```

dove `d` è in mm. Questo coefficiente tiene conto dell'effetto scala ("size effect").

```python
k = min(1 + np.sqrt(200 / d), 2.0) if d > 0 else 1.0
```

Esempio Pilastro P1 (d=447): k = min(1 + sqrt(200/447), 2.0) = min(1.669, 2.0) = **1.669**

### Passo 4 — Tensione minima di taglio nu_min

**Formula (EN 1992-1-1 §6.2.2, Eq. 6.3N, nota):**

```
nu_min = 0.035 * k^(3/2) * f_ck^(1/2)
```

```python
nu_min = 0.035 * k ** 1.5 * f_ck ** 0.5
```

Esempio P1: nu_min = 0.035 * 1.669^1.5 * 32^0.5 = **0.4269 MPa**

### Passo 5 — Rapporto geometrico di armatura rho_l

**Formula (EN 1992-1-1 §6.2.2, Eq. 6.1):**

```
rho_l = min(A_s / (b_w * d),  0.02)
```

Il limite superiore di 0.02 è imposto dalla norma.

```python
rho_l = min(A_s / (b_w * d), 0.02) if (b_w * d) > 0 else 0.0
```

Esempio P1 (As=1200, bw=400, d=447): rho_l = min(1200/(400*447), 0.02) = min(0.00671, 0.02) = **0.00671**

### Passo 6 — Tensione di compressione sigma_cp

**Formula (EN 1992-1-1 §6.2.2, Eq. 6.4N):**

```
Se N_Ed > 0 (compressione):
    A_c = b * d - A_s
    sigma_cp = min(N_Ed / A_c,  0.2 * f_ck)   [MPa]
Altrimenti:
    sigma_cp = 0
```

La compressione assiale migliora la resistenza a taglio. Il valore è limitato a 0.2 * f_ck.

```python
if N_Ed > 0:
    A_c = b * d - A_s
    sigma_cp = min(N_Ed / A_c, 0.2 * f_ck) if A_c > 0 else 0.0
else:
    sigma_cp = 0.0
```

Esempio P1 (N_Ed=500000 N, b=400, d=447, As=1200):
A_c = 400*447 - 1200 = 177600 mm²
sigma_cp = min(500000/177600, 0.2*32) = min(2.815, 6.4) = **2.815 MPa**

### Passo 7 — Resistenza a taglio V_Rd,c (formula principale)

**Formula (EN 1992-1-1 §6.2.2, Eq. 6.2.a):**

```
V_Rd,c = [ (0.18/gamma_c) * k * (100 * rho_l * f_ck)^(1/3)  +  0.15 * sigma_cp ] * b_w * d
```

```python
V_Rd_1 = (0.18 * k * (100 * rho_l * f_ck) ** (1/3) / gamma_c
          + 0.15 * sigma_cp) * b_w * d / 1000    # risultato in kN
```

Esempio P1: V_Rd,1 = (0.18/1.5 * 1.669 * (100*0.00671*32)^(1/3) + 0.15*2.815) * 400 * 447 / 1000 = **175.04 kN**

### Passo 8 — Resistenza a taglio V_Rd,c (formula con nu_min)

**Formula (EN 1992-1-1 §6.2.2, Eq. 6.2.b):**

```
V_Rd,c,min = (nu_min + 0.15 * sigma_cp) * b_w * d
```

```python
V_Rd_2 = (nu_min + 0.15 * sigma_cp) * b_w * d / 1000    # risultato in kN
```

Esempio P1: V_Rd,2 = (0.4269 + 0.15*2.815) * 400 * 447 / 1000 = **151.83 kN**

### Passo 9 — Resistenza finale e verifica

**Formula:**

```
V_Rd,c = max(V_Rd,1,  V_Rd,2)

Verifica:  V_Ed <= V_Rd,c
```

```python
V_Rd = max(V_Rd_1, V_Rd_2)
verificato = V_Ed <= V_Rd
```

Esempio P1: V_Rd = max(175.04, 151.83) = **175.04 kN**
Verifica: V_Ed = 67.85 kN <= 175.04 kN → **VERIFICATO**

---

## 5. Verifica a pressoflessione deviata (Dominio M-N)

**File:** `DominioMMN.py` + `Verifica.py` (metodo `dominio_mmn()`)
**Riferimenti normativi:** NTC2018 §4.1.2.1.2 / EN 1992-1-1 §6.1, §5.8.9

Questa verifica determina se la sezione resiste alla combinazione di sforzo normale N e momenti flettenti Mx, My. Si utilizza un'analisi a fibre della sezione discretizzata.

### 5.1 Legame costitutivo del calcestruzzo

**Riferimento:** NTC2018 §4.1.2.1.2.1 / EN 1992-1-1 §3.1.7

Il codice implementa un legame **trilineare** per il calcestruzzo in compressione (trazione nulla):

```
Convenzione: Compressione < 0, Trazione > 0

Ramo 1 (0 > epsilon > epsilon_c1):
    sigma = epsilon * (sigma_c1 / epsilon_c1)      [ramo elastico lineare]

Ramo 2 (epsilon_c1 > epsilon > epsilon_c2):
    sigma = sigma_c1 + (epsilon - epsilon_c1) * (sigma_c2 - sigma_c1) / (epsilon_c2 - epsilon_c1)

Ramo 3 (epsilon_c2 > epsilon >= epsilon_cu):
    sigma = sigma_c2                                [plateau plastico]

Per epsilon > 0 (trazione):
    sigma = 0                                       [nessuna resistenza a trazione]
```

Valori di default: epsilon_c1 = -0.0015, sigma_c1 = -15 MPa, epsilon_c2 = -0.002, sigma_c2 = -20 MPa, epsilon_cu = -0.0035

```python
# DominioMMN.py — sigma_calcestruzzo()
def sigma_calcestruzzo(eps, eps_c1=-0.0015, sig_c1=-15.0,
                       eps_c2=-0.002, sig_c2=-20.0, eps_cu=-0.0035):
    sig = np.zeros_like(eps)
    mask1 = (eps <= 0)     & (eps > eps_c1)
    mask2 = (eps <= eps_c1) & (eps > eps_c2)
    mask3 = (eps <= eps_c2) & (eps >= eps_cu)
    sig[mask1] = eps[mask1] * (sig_c1 / eps_c1)          # ramo 1
    sig[mask2] = sig_c1 + (eps[mask2] - eps_c1) * ((sig_c2 - sig_c1) / (eps_c2 - eps_c1))  # ramo 2
    sig[mask3] = sig_c2                                    # ramo 3
    return sig
```

### 5.2 Legame costitutivo dell'acciaio

**Riferimento:** NTC2018 §11.3.2 / EN 1992-1-1 §3.2.7

Il codice implementa un legame **elasto-plastico perfetto** (bilineare simmetrico):

```
Deformazione di snervamento:
    epsilon_yd = f_yd / E_s

Ramo elastico (|epsilon| <= epsilon_yd):
    sigma = epsilon * E_s

Ramo plastico (epsilon_yd < |epsilon| <= epsilon_su):
    sigma = sign(epsilon) * f_yd

Oltre epsilon_su:
    sigma = 0 (rottura)
```

```python
# DominioMMN.py — sigma_acciaio()
def sigma_acciaio(eps, Es=200000.0, fyd=391.0, eps_su=0.04):
    eps_yd = fyd / Es
    sig = np.zeros_like(eps)
    mask_el = np.abs(eps) <= eps_yd
    mask_pl = (np.abs(eps) > eps_yd) & (np.abs(eps) <= eps_su)
    sig[mask_el] = eps[mask_el] * Es           # ramo elastico
    sig[mask_pl] = np.sign(eps[mask_pl]) * fyd  # ramo plastico
    return sig
```

### 5.3 Discretizzazione della sezione a fibre

**Riferimento:** Metodo numerico generale — EN 1992-1-1 §6.1(5)

La sezione rettangolare viene divisa in una griglia di `num_fibre_x * num_fibre_y` fibre (default 50 x 50 = 2500 fibre). Ogni fibra ha:
- coordinate (y, x) rispetto al baricentro della sezione
- area tributaria = (b / num_fibre_x) * (h / num_fibre_y)

Le fibre sono rappresentate come matrice [N_fibre x 4]: `[1, y, x, area]`.
Il valore `1` nella prima colonna serve per il calcolo matriciale della deformazione.

```python
# DominioMMN.py — crea_sezione()
def crea_sezione(b, h, num_fibre_y=50, num_fibre_x=50):
    y_coords = np.linspace(-h / 2, h / 2, num_fibre_y)
    x_coords = np.linspace(-b / 2, b / 2, num_fibre_x)
    Xg, Yg = np.meshgrid(x_coords, y_coords)
    area_fibra = (b / num_fibre_x) * (h / num_fibre_y)
    return np.column_stack((
        np.ones(Xg.size),
        Yg.ravel(), Xg.ravel(),
        np.full(Xg.size, area_fibra)
    ))
```

Le **barre di armatura** sono posizionate ai 4 angoli della sezione, a distanza `c_nom` dai bordi:

```python
# DominioMMN.py — verifica_sezione_mmn() (posizionamento barre)
_barre_acciaio = np.array([
    [1, -h/2 + c_nom, -b/2 + c_nom, Area_barra],   # angolo inf-sx
    [1, -h/2 + c_nom,  b/2 - c_nom, Area_barra],   # angolo inf-dx
    [1,  h/2 - c_nom, -b/2 + c_nom, Area_barra],   # angolo sup-sx
    [1,  h/2 - c_nom,  b/2 - c_nom, Area_barra],   # angolo sup-dx
])
```

### 5.4 Integrazione degli sforzi

**Principio:** ipotesi di Bernoulli (sezioni piane) → la deformazione di ogni fibra è una funzione lineare della posizione:

```
epsilon(y, x) = epsilon_0 + chi_x * y + chi_y * x
```

dove:
- `epsilon_0` = deformazione assiale al baricentro
- `chi_x` = curvatura attorno all'asse x (flessione in direzione y)
- `chi_y` = curvatura attorno all'asse y (flessione in direzione x)

In forma matriciale: `epsilon = [1, y, x] * [epsilon_0, chi_x, chi_y]^T`

Gli sforzi risultanti si ottengono integrando le tensioni su tutte le fibre:

```
N  = somma(sigma_cls_i * A_i)  +  somma(sigma_acc_j * A_j)
Mx = somma(sigma_cls_i * A_i * y_i)  +  somma(sigma_acc_j * A_j * y_j)
My = somma(sigma_cls_i * A_i * x_i)  +  somma(sigma_acc_j * A_j * x_j)
```

```python
# DominioMMN.py — calcola_sforzi()
def calcola_sforzi(eps_0, chi_x, chi_y, fyd=391.0, Es=200000.0, eps_su=0.04):
    v = np.array([eps_0, chi_x, chi_y])

    # Deformazione e tensione in ogni fibra di calcestruzzo
    eps_cls = _fibre_cls[:, :3] @ v       # [1, y, x] * [eps_0, chi_x, chi_y]
    sig_cls = sigma_calcestruzzo(eps_cls)
    f_cls   = sig_cls * _fibre_cls[:, 3]  # forza = sigma * area

    # Deformazione e tensione in ogni barra di acciaio
    eps_acc = _barre_acciaio[:, :3] @ v
    sig_acc = sigma_acciaio(eps_acc, Es=Es, fyd=fyd, eps_su=eps_su)
    f_acc   = sig_acc * _barre_acciaio[:, 3]

    # Risultanti
    N  = np.sum(f_cls) + np.sum(f_acc)
    Mx = np.sum(f_cls * _fibre_cls[:, 1])    + np.sum(f_acc * _barre_acciaio[:, 1])
    My = np.sum(f_cls * _fibre_cls[:, 2])    + np.sum(f_acc * _barre_acciaio[:, 2])
    return N, Mx, My, np.min(eps_cls), np.max(eps_acc)
```

### 5.5 Ricerca dell'equilibrio e momento resistente

#### Passo 1 — Equilibrio allo sforzo normale (metodo di Brent)

Per una data curvatura (chi_x, chi_y), si cerca il valore di epsilon_0 tale che lo sforzo normale risultante N sia uguale allo sforzo normale di progetto N_sd.

Si utilizza il **metodo di Brent** (scipy.optimize.brentq) nell'intervallo [-0.05, 0.05]:

```python
# DominioMMN.py — trova_equilibrio_N()
def trova_equilibrio_N(N_target, chi_x, chi_y, fyd, Es, eps_su):
    def res(eps_0):
        return calcola_sforzi(eps_0, chi_x, chi_y, fyd, Es, eps_su)[0] - N_target
    try:
        return brentq(res, -0.05, 0.05)
    except ValueError:
        return None   # nessuna soluzione nell'intervallo
```

#### Passo 2 — Ricerca del momento massimo per curvatura incrementale

Il momento resistente si ottiene incrementando progressivamente la curvatura fino a raggiungere una delle deformazioni limite:

```
Condizione di arresto:
    epsilon_c,min <= epsilon_cu = -0.0035   (rottura calcestruzzo)
    oppure
    epsilon_s,max >= epsilon_su = 0.04      (rottura acciaio)
```

Il procedimento:
1. Si parte da chi = 0
2. Si incrementa chi di un passo `step = 1e-6`
3. Per ogni chi, si trova epsilon_0 con il metodo di Brent
4. Si calcolano N, Mx, My e le deformazioni estreme
5. Se una deformazione limite è superata → si restituisce l'ultimo Mx valido

```python
# DominioMMN.py — calcola_momento_massimo()
def calcola_momento_massimo(N_target, dir_x=True, fyd=391.0, Es=200000.0,
                             eps_su=0.04, lim_eps_cu=-0.0035):
    step = 1e-6
    chi = 0.0
    Mx_max = My_max = 0.0
    while True:
        chi += step
        chi_x = chi if dir_x else 0.0
        chi_y = 0.0 if dir_x else chi
        eps_0 = trova_equilibrio_N(N_target, chi_x, chi_y, fyd, Es, eps_su)
        if eps_0 is None:
            break
        N, Mx, My, eps_c_min, eps_s_max = calcola_sforzi(
            eps_0, chi_x, chi_y, fyd, Es, eps_su)
        if eps_c_min <= lim_eps_cu or eps_s_max >= eps_su:
            break                    # deformazione limite raggiunta
        Mx_max, My_max = Mx, My      # aggiorna momento resistente
    return Mx_max if dir_x else My_max
```

### 5.6 Verifica finale

**File:** `Verifica.py` — metodo `dominio_mmn()` + `DominioMMN.py` — `verifica_sezione_mmn()`

#### Passo 1 — Conversione sollecitazioni

```python
# Verifica.py — dominio_mmn()
N_N    = elemento.sollecitazioni[0] * 1000    # kN → N
Mx_Nmm = elemento.sollecitazioni[2] * 1e6     # kNm → N*mm
My_Nmm = My_kNm * 1e6                         # kNm → N*mm
```

#### Passo 2 — Setup della sezione

```python
# DominioMMN.py — verifica_sezione_mmn()
_fibre_cls = crea_sezione(b=b, h=h)              # ricrea la griglia di fibre
# Posizionamento 4 barre d'angolo
_barre_acciaio = np.array([
    [1, -h/2 + c_nom, -b/2 + c_nom, Area_barra],
    [1, -h/2 + c_nom,  b/2 - c_nom, Area_barra],
    [1,  h/2 - c_nom, -b/2 + c_nom, Area_barra],
    [1,  h/2 - c_nom,  b/2 - c_nom, Area_barra],
])
```

#### Passo 3 — Calcolo momenti resistenti nelle due direzioni

```python
Mx_res = calcola_momento_massimo(N_sd, dir_x=True,  fyd=fyd, Es=Es, eps_su=eps_su)
My_res = calcola_momento_massimo(N_sd, dir_x=False, fyd=fyd, Es=Es, eps_su=eps_su)
```

#### Passo 4 — Calcolo dei margini

**Criterio di verifica:**

```
Delta_Mx = Mx_Rd - |Mx_Ed|
Delta_My = My_Rd - |My_Ed|

delta_min = min(Delta_Mx, Delta_My)

Se delta_min >= 0 → VERIFICATO
Se delta_min <  0 → NON VERIFICATO
```

```python
Delta_Mx = Mx_res - abs(Mx_sd)
Delta_My = My_res - abs(My_sd)
min_delta = min(Delta_Mx, Delta_My)
```

---

## 6. Verifica a fessurazione

**File:** `Verifica.py` — metodo `fessurazione()`
**Riferimenti normativi:** EN 1992-1-1 §7.3 / NTC2018 §4.1.2.2.4

Questa verifica calcola l'ampiezza caratteristica delle fessure w_k e la confronta con il limite w_lim (tipicamente 0.3 mm per strutture ordinarie).

### Passo 1 — Lettura dei dati dall'elemento

```python
# Verifica.py — fessurazione()
h   = elemento.h              # altezza sezione (mm)
d   = elemento.d              # altezza utile (mm)
b   = elemento.b              # larghezza sezione (mm)
E_s = elemento.acc.E_s        # modulo elastico acciaio (MPa)
E_c = elemento.cls.E_cm()     # modulo elastico cls (MPa)
c   = elemento.c_nom          # copriferro nominale (mm)
phi_b = phi_barre if phi_barre is not None else elemento.phi_long  # diametro barre (mm)
```

### Passo 2 — Altezza efficace della zona tesa

**Formula (EN 1992-1-1 §7.3.2(3), Fig. 7.1):**

```
h_c,eff = min(2.5 * (h - d),  (h - x) / 3,  h / 2)
```

dove `x` = profondità dell'asse neutro (approssimata a 0 se non calcolata esplicitamente).

```python
x = 0.0   # asse neutro approssimato
h_c_eff = min(2.5 * (h - d), (h - x) / 3, h / 2)
```

### Passo 3 — Rapporto di armatura efficace rho_p,eff

Il calcolo differisce tra armatura **uniassiale** (travi/pilastri) e **biassiale** (solai):

#### Caso uniassiale (travi, pilastri)

**Formula (EN 1992-1-1 §7.3.2(3)):**

```
A_c,eff = min(b, 1000) * h_c,eff
rho_p,eff = A_s / A_c,eff
```

```python
# Verifica.py — caso uniassiale
A_s_eff = arm.A_s_trazione if arm.A_s_trazione > 0 else 1.0
A_c_eff = min(b, 1000) * h_c_eff
rho_eff = A_s_eff / A_c_eff if A_c_eff > 0 else 0.01
```

#### Caso biassiale (solai)

Per i solai si calcola rho_eff in ciascuna direzione (x e y) su una striscia di 1 m di larghezza, e si usa la **direzione più sfavorevole** (rho_eff minore → fessure più ampie):

```
A_c,eff,x = 1000 * h_c,eff     [mm² per striscia 1 m, dir. x]
A_c,eff,y = 1000 * h_c,eff     [mm² per striscia 1 m, dir. y]

rho_eff,x = Asx_inf / A_c,eff,x
rho_eff,y = Asy_inf / A_c,eff,y

rho_eff = min(rho_eff,x, rho_eff,y)     [direzione critica]
```

```python
# Verifica.py — caso biassiale
A_c_eff_x = 1000.0 * h_c_eff
A_c_eff_y = 1000.0 * h_c_eff
rho_eff_x = arm.Asx_inf / A_c_eff_x if A_c_eff_x > 0 else 0.01
rho_eff_y = arm.Asy_inf / A_c_eff_y if A_c_eff_y > 0 else 0.01
rho_eff   = min(rho_eff_x, rho_eff_y)
A_s_eff   = min(arm.Asx_inf, arm.Asy_inf)
```

### Passo 4 — Tensione nell'acciaio

Se non fornita esternamente (`sigma_s_MPa`), la tensione nell'acciaio è stimata dalla sollecitazione di flessione:

**Formula:**

```
sigma_s = M_Ed / (A_s * z)
```

dove `z = 0.9 * d` è il braccio della coppia interna.

```python
if sigma_s_MPa is not None:
    sigma_s = sigma_s_MPa
else:
    M_Nmm = abs(elemento.sollecitazioni[2]) * 1e6   # kNm → N*mm
    z = 0.9 * d
    sigma_s = M_Nmm / (A_s_eff * z) if (A_s_eff * z) > 0 else 0.0
```

### Passo 5 — Deformazione media differenziale (epsilon_sm - epsilon_cm)

**Formula (EN 1992-1-1 §7.3.4, Eq. 7.9):**

```
epsilon_sm = sigma_s / E_s  -  k_t * f_ctm / (rho_p,eff * E_s)

epsilon_cm = k_t * f_ctm / E_c

epsilon_sm - epsilon_cm >= 0.6 * sigma_s / E_s     [condizione minima]
```

dove:
- `k_t` = 0.6 per carico di breve durata, **0.4** per carico di lunga durata
- `f_ctm` = resistenza media a trazione del calcestruzzo

```python
k_t = 0.4   # carico di lunga durata
eps_sm = (sigma_s / E_s
          - k_t * elemento.cls.f_ctm() / (rho_eff * E_s)
          if rho_eff > 0 else 0.0)
eps_cm = k_t * elemento.cls.f_ctm() / E_c
eps_sm_cm = max(eps_sm - eps_cm, 0.6 * sigma_s / E_s)
```

### Passo 6 — Distanza massima tra le fessure s_r,max

**Formula (EN 1992-1-1 §7.3.4, Eq. 7.11):**

```
s_r,max = k3 * c  +  k1 * k2 * k4 * phi_eq / rho_p,eff
```

dove:
| Coefficiente | Valore | Significato |
|-------------|--------|-------------|
| k1 | 0.8 | barre ad aderenza migliorata (nervate) |
| k2 | 0.5 | flessione pura |
| k3 | 3.4 | (valore raccomandato) |
| k4 | 0.425 | (valore raccomandato) |
| phi_eq | phi_b | diametro equivalente delle barre |

```python
k1 = 0.8
k2 = 0.5
k3 = 3.4
k4 = 0.425
phi_eq = phi_b
s_r_max = k3 * c + k1 * k2 * k4 * phi_eq / rho_eff
```

### Passo 7 — Ampiezza caratteristica delle fessure w_k

**Formula (EN 1992-1-1 §7.3.4, Eq. 7.8):**

```
w_k = s_r,max * (epsilon_sm - epsilon_cm)
```

```python
w_k = s_r_max * eps_sm_cm
```

### Passo 8 — Verifica

**Criterio:**

```
w_k <= w_lim

Tipicamente w_lim = 0.3 mm (NTC2018 Tab. 4.1.IV, condizioni ambientali ordinarie)
```

```python
verificato = w_k <= w_lim
```

---

## 7. Analisi del solaio piastra (Metodo di Levy)

**File:** `Solaio.py` — funzione `analisi_solaio()`
**Riferimenti:** Teoria delle piastre di Kirchhoff / Metodo di Levy (serie trigonometriche doppie) / EN 1992-1-1 §6.1 e Annex I

Il solaio è modellato come una **piastra rettangolare sottile** (teoria di Kirchhoff), appoggiata su 4 lati, soggetta a carico distribuito uniforme. L'analisi si svolge in più fasi.

### 7.1 Rigidezza flessionale della piastra

**Formula (Kirchhoff):**

```
D = E * t^3 / (12 * (1 - v^2))
```

dove:
- `E` = E_cm del calcestruzzo (MPa)
- `t` = spessore della piastra (mm)
- `v` = coefficiente di Poisson (0.15)

```python
# Solaio.py — analisi_solaio()
D = (E * t**3) / (12 * (1 - v**2))
```

Viene poi calcolato il coefficiente ausiliario:

```
C = p / (D * pi^4)
```

dove `p` = carico distribuito (MPa = N/mm^2).

```python
C = p / (D * pi**4)
```

### 7.2 Soluzione in serie trigonometriche (Levy)

La soluzione dello spostamento trasversale w(x, y) è espressa come somma di tre contributi in serie trigonometriche:

#### Contributo 1 — Solo indice m (direzione x)

**Formula:**

```
Per m = 1, 2, ..., M:
    A_m = (1/m^4) * sin(m*pi*alpha) / (m*pi*alpha)

    w   += 2 * a^4 * A_m * (1 - cos(m*pi*x/a))
    w'' += 2 * a^4 * A_m * (m*pi/a)^2 * cos(m*pi*x/a)         [d^2w/dx^2]
    w'''+=  -2 * a^4 * A_m * (m*pi/a)^3 * sin(m*pi*x/a)       [d^3w/dx^3]
```

```python
for m in range(1, max_mn + 1):
    Am = (1 / m**4) * (np.sin(m * pi * alpha) / (m * pi * alpha))
    W      += (2 * a**4 * Am) * (1 - np.cos(m * pi * X / a))
    d2wdx2 += (2 * a**4 * Am) * (m * pi / a)**2 * np.cos(m * pi * X / a)
    d3wdx3 += (-2 * a**4 * Am) * (m * pi / a)**3 * np.sin(m * pi * X / a)
```

#### Contributo 2 — Solo indice n (direzione y)

**Formula analoga** a quella del contributo 1, con scambio di ruoli x ↔ y:

```
Per n = 1, 2, ..., N:
    A_n = (1/n^4) * sin(n*pi*beta) / (n*pi*beta)

    w   += 2 * b^4 * A_n * (1 - cos(n*pi*y/b))
    w'' += 2 * b^4 * A_n * (n*pi/b)^2 * cos(n*pi*y/b)         [d^2w/dy^2]
    w'''+=  -2 * b^4 * A_n * (n*pi/b)^3 * sin(n*pi*y/b)       [d^3w/dy^3]
```

```python
for n in range(1, max_mn + 1):
    An = (1 / n**4) * (np.sin(n * pi * beta) / (n * pi * beta))
    W      += (2 * b**4 * An) * (1 - np.cos(n * pi * Y / b))
    d2wdy2 += (2 * b**4 * An) * (n * pi / b)**2 * np.cos(n * pi * Y / b)
    d3wdy3 += (-2 * b**4 * An) * (n * pi / b)**3 * np.sin(n * pi * Y / b)
```

#### Contributo 3 — Doppia sommatoria m, n

**Formula:**

```
Per m = 1..M, n = 1..N:
    A_mn = sin(m*pi*alpha) * sin(n*pi*beta) / (m*n*pi^2*alpha*beta*(m^2*b^2 + n^2*a^2)^2)

    K = 4 * a^4 * b^4 * A_mn

    w       += K * (1 - cos_m * cos_n)
    d^2w/dx^2   += K * (m*pi/a)^2 * cos_m * cos_n
    d^2w/dy^2   += K * (n*pi/b)^2 * cos_m * cos_n
    d^2w/dxdy   += K * (-pi^2 * m*n / (a*b)) * sin_m * sin_n
    d^3w/dx^3   += -K * (m*pi/a)^3 * sin_m * cos_n
    d^3w/dy^3   += -K * (n*pi/b)^3 * cos_m * sin_n
    d^3w/dxdy^2 += K * (-pi^3 * (m/a) * (n/b)^2) * sin_m * cos_n
    d^3w/dx^2dy += K * (-pi^3 * (m/a)^2 * (n/b)) * cos_m * sin_n
```

dove:
- `cos_m = cos(m*pi*x/a)`, `sin_m = sin(m*pi*x/a)`
- `cos_n = cos(n*pi*y/b)`, `sin_n = sin(n*pi*y/b)`

```python
for m in range(1, max_mn + 1):
    for n in range(1, max_mn + 1):
        Amn = ((np.sin(m * pi * alpha) * np.sin(n * pi * beta))
               / (m * n * pi**2 * alpha * beta)) \
              / (m**2 * b**2 + n**2 * a**2)**2
        cos_m = np.cos(m * pi * X / a)
        cos_n = np.cos(n * pi * Y / b)
        sin_m = np.sin(m * pi * X / a)
        sin_n = np.sin(n * pi * Y / b)
        K = 4 * a**4 * b**4 * Amn
        W        += K * (1 - cos_m * cos_n)
        d2wdx2   += K * (m * pi / a)**2       * cos_m * cos_n
        d2wdy2   += K * (n * pi / b)**2       * cos_m * cos_n
        d2wdxdy  += K * (-pi**2 * m * n / (a * b)) * sin_m * sin_n
        d3wdx3   += -K * (m * pi / a)**3      * sin_m * cos_n
        d3wdy3   += -K * (n * pi / b)**3      * cos_m * sin_n
        d3wdxdy2 += K * (-pi**3 * (m / a) * (n / b)**2) * sin_m * cos_n
        d3wdx2dy += K * (-pi**3 * (m / a)**2 * (n / b)) * cos_m * sin_n
```

#### Applicazione delle costanti finali

Il fattore di scala finale incorpora il numero di appoggi e la costante C:

```
fc = (1 / n_appoggi) * C

w *= fc
Chi_x  = -(d^2w/dx^2 * fc)         [curvatura in dir. x]
Chi_y  = -(d^2w/dy^2 * fc)         [curvatura in dir. y]
Chi_xy = -(d^2w/dxdy * fc)         [curvatura torsionale]
```

Le derivate terze vengono scalate solo con C (senza il fattore appoggi):

```python
fc = fattore_appoggi * C      # = (1/4) * p / (D * pi^4)
W       *= fc
Xx       = -(d2wdx2   * fc)   # curvature
Xy       = -(d2wdy2   * fc)
Xxy      = -(d2wdxdy  * fc)
d3wdx3   *= C                 # derivate terze per i tagli
d3wdy3   *= C
d3wdxdy2 *= C
d3wdx2dy *= C
```

### 7.3 Calcolo delle sollecitazioni interne

Dalle curvature e dalle derivate terze si calcolano momenti e tagli secondo la teoria di Kirchhoff.

#### Momenti flettenti e torcente

**Formule (Kirchhoff):**

```
Mx  = D * (Chi_x + v * Chi_y)           [momento flettente dir. x, N*mm/mm]
My  = D * (v * Chi_x + Chi_y)           [momento flettente dir. y, N*mm/mm]
Mxy = D * (1 - v) * Chi_xy              [momento torcente, N*mm/mm]
```

```python
Mx  = D * (Xx + v * Xy)
My  = D * (v * Xx + Xy)
Mxy = D * (1 - v) * Xxy
```

#### Taglio di Kirchhoff e taglio equivalente

**Formule:**

```
Tx  = -D * (d^3w/dx^3 + (2-v) * d^3w/dxdy^2)      [taglio equivalente dir. x]
Ty  = -D * ((2-v) * d^3w/dx^2dy + d^3w/dy^3)       [taglio equivalente dir. y]
TxK = -D * (d^3w/dx^3 + v * d^3w/dxdy^2)           [taglio Kirchhoff dir. x]
TyK = -D * (v * d^3w/dx^2dy + d^3w/dy^3)           [taglio Kirchhoff dir. y]
```

```python
Tx  = -D * (d3wdx3   + (2 - v) * d3wdxdy2)
Ty  = -D * ((2 - v) * d3wdx2dy + d3wdy3)
TxK = -D * (d3wdx3   + v * d3wdxdy2)
TyK = -D * (v * d3wdx2dy + d3wdy3)
```

### 7.4 Dimensionamento armature con metodo elastico

Questo metodo calcola l'armatura necessaria a partire dai **momenti principali** della piastra.

#### Passo 1 — Momenti principali

**Formula:**

```
M1 = (Mx + My)/2 + sqrt(((Mx - My)/2)^2 + Mxy^2)     [momento principale maggiore]
M2 = (Mx + My)/2 - sqrt(((Mx - My)/2)^2 + Mxy^2)     [momento principale minore]
theta = 0.5 * arctan2(2*Mxy, Mx - My)                  [angolo direzione principale]
```

```python
M1    = (Mx + My) / 2 + np.sqrt(((Mx - My) / 2)**2 + Mxy**2)
M2    = (Mx + My) / 2 - np.sqrt(((Mx - My) / 2)**2 + Mxy**2)
theta = 0.5 * np.arctan2(2 * Mxy, (Mx - My))
```

#### Passo 2 — Forze membranali equivalenti

```
N1 = M1 / d
N2 = M2 / d
```

#### Passo 3 — Ottimizzazione per angolo alpha

Per una serie di angoli alpha da 0 a 45 gradi, si calcolano le forze nell'armatura nelle due direzioni principali, tenendo conto della componente deviatorica:

```
Z1(alpha) = N1 + ((N1-N2)/2) * (1 - tan(alpha)) * sin(2*alpha)
Z2(alpha) = N2 + ((N1-N2)/2) * (1 - tan(alpha)) * sin(2*alpha)
Db(alpha) = (N1 - N2) * sin(2*alpha)
```

```python
for k, a_deg in enumerate(alpha_range_1):
    al = np.deg2rad(a_deg)
    Z1[k] = N1 + ((N1 - N2) / 2) * (1 - np.tan(al)) * np.sin(2 * al)
    Z2[k] = N2 + ((N1 - N2) / 2) * (1 - np.tan(al)) * np.sin(2 * al)
    Db[k] = (N1 - N2) * np.sin(2 * al)
```

#### Passo 4 — Armatura richiesta

Si separano le componenti di trazione (armatura superiore per compressione, armatura inferiore per trazione):

```
Z_sup = max(-Z1, 0) + max(-Z2, 0)     [inviluppo su alpha]
Z_inf = max(Z1, 0) + max(Z2, 0)       [inviluppo su alpha]

As_sup = (max_alpha(Z_sup) + max_alpha(|Db|)/2) / f_yd * 1000    [mm^2/m]
As_inf = (max_alpha(Z_inf) + max_alpha(|Db|)/2) / f_yd * 1000    [mm^2/m]
```

```python
Z_sup = np.maximum(-Z1, 0) + np.maximum(-Z2, 0)
Z_inf = np.maximum(Z1, 0)  + np.maximum(Z2, 0)
As_sup_el = (np.max(Z_sup, axis=0) + np.max(np.abs(Db), axis=0) / 2) / fyd * 1000
As_inf_el = (np.max(Z_inf, axis=0) + np.max(np.abs(Db), axis=0) / 2) / fyd * 1000
```

### 7.5 Dimensionamento armature con metodo Wood-Armer

**Riferimento:** Wood, R.H. (1968) / EN 1992-1-1, Annex I (informativo)

Il metodo di Wood-Armer separa l'armatura in direzione x e y, tenendo conto del momento torcente Mxy.

#### Passo 1 — Braccio interno

```
z = 0.9 * d
```

```python
z_arm = 0.9 * d
```

#### Passo 2 — Momenti di progetto Wood-Armer

**Armatura inferiore** (zona tesa):

```
Mux_inf = max(0,  Mx + |Mxy|)
Muy_inf = max(0,  My + |Mxy|)
```

**Armatura superiore** (zona compressa, solo se necessaria):

```
Se Mx < -|Mxy|:   Mux_sup = |Mx - |Mxy||
Altrimenti:        Mux_sup = 0

Se My < -|Mxy|:   Muy_sup = |My - |Mxy||
Altrimenti:        Muy_sup = 0
```

```python
Mux_inf = np.maximum(0, Mx + np.abs(Mxy))
Muy_inf = np.maximum(0, My + np.abs(Mxy))
Mux_sup = np.where(Mx < -np.abs(Mxy), np.abs(Mx - np.abs(Mxy)), 0)
Muy_sup = np.where(My < -np.abs(Mxy), np.abs(My - np.abs(Mxy)), 0)
```

#### Passo 3 — Armature richieste

```
Asx_inf = Mux_inf / (f_yd * z) * 1000     [mm^2/m]
Asy_inf = Muy_inf / (f_yd * z) * 1000     [mm^2/m]
Asx_sup = Mux_sup / (f_yd * z) * 1000     [mm^2/m]
Asy_sup = Muy_sup / (f_yd * z) * 1000     [mm^2/m]
```

```python
Asx_inf = (Mux_inf / (fyd * z_arm)) * 1000
Asy_inf = (Muy_inf / (fyd * z_arm)) * 1000
Asx_sup = (Mux_sup / (fyd * z_arm)) * 1000
Asy_sup = (Muy_sup / (fyd * z_arm)) * 1000
```

#### Passo 4 — Aggiornamento armatura sull'elemento

I valori massimi delle armature calcolate vengono assegnati all'elemento solaio come armatura biassiale:

```python
solaio.aggiorna_armatura(Armatura(
    Asx_inf=np.max(Asx_inf),
    Asy_inf=np.max(Asy_inf),
    Asx_sup=np.max(Asx_sup),
    Asy_sup=np.max(Asy_sup),
))
```

Queste armature vengono poi utilizzate dalla verifica a fessurazione per valutare l'ampiezza delle fessure nel solaio.

---

## Riepilogo dei riferimenti normativi

| Verifica | Norma | Sezioni |
|----------|-------|---------|
| Proprietà calcestruzzo | EN 1992-1-1 | §3.1, Tab. 3.1 |
| Proprietà acciaio | EN 1992-1-1 / NTC2018 | §3.2 / §11.3.2 |
| Copriferro | EN 1992-1-1 | §4.4.1, Tab. 4.4N |
| Taglio senza armatura | EN 1992-1-1 / NTC2018 | §6.2.2 / §4.1.2.1.3.1 |
| Pressoflessione (M-N) | EN 1992-1-1 / NTC2018 | §6.1 / §4.1.2.1.2 |
| Fessurazione | EN 1992-1-1 / NTC2018 | §7.3 / §4.1.2.2.4 |
| Analisi piastra (Levy) | Teoria di Kirchhoff | — |
| Wood-Armer | Wood (1968) / EN 1992-1-1 Annex I | — |
