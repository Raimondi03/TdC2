"""
main.py — Punto di ingresso del calcolo strutturale.

Struttura:
  1. Definizione del Progetto (materiali + copriferro) — UNA SOLA VOLTA
  2. Definizione degli elementi strutturali
  3. Chiamata delle verifiche nell'ordine desiderato
     → ogni verifica salva i risultati nell'elemento
     → le verifiche successive possono usare quei risultati

Aggiungere un nuovo elemento = aggiungere un blocco analogo,
senza toccare nessun altro file.
"""

import numpy as np

from Materiale   import CLS, ACC
from Copriferro  import CalcoloCopriferro
from Progetto    import Progetto
from Elemento    import Pilastro, Trave, SolaioElemento
from Armatura    import Armatura
from Verifica    import Verifica
from Solaio      import analisi_solaio

# ===========================================================================
# 1. PROGETTO — parametri globali definiti una volta sola
# ===========================================================================

prog = Progetto(
    nome       = "Edificio residenziale — Lotto A",
    cls        = CLS("C32/40"),
    acc        = ACC("B450C"),
    copriferro = CalcoloCopriferro(
        dim_max_inerti      = 32.0,
        disp_barre          = "isolate",
        nB                  = 1,
        phi                 = 20.0,
        Classe_Esposizione  = "XC3",
        Classe_Strutturale  = "S4",
        Copriferro_Deviazione = 10.0,
    )
)

prog.descrivi()

# Istanza del motore di verifica (stateless — può essere riutilizzata)
ver = Verifica()


# ===========================================================================
# 2. PILASTRO P1
# ===========================================================================

p1 = Pilastro(
    progetto = prog,
    nome     = "Pilastro P1",
    b=400, h=500,
    N_kN  = -500.0,     # compressione
    V_kN  =   67.85,
    M_kNm =  400.0,
    My_kNm=    0.0,     # flessione retta
    phi_long   = 20.0,
    phi_staffe =  8.0,
)

p1.armatura = Armatura(As_inf=1200.0, As_sup=1200.0)

# 2a. Taglio
ver.taglio(p1)

# 2b. Dominio M-N (pressoflessione)
#     usa fyd e c_nom dal progetto, non servono parametri extra
ver.dominio_mmn(p1)

# 2c. Fessurazione
#     sigma_s può essere calcolata esternamente o stimata internamente
ver.fessurazione(p1, n_barre=4, w_lim=0.3)

# Accesso ai risultati calcolati (esempio di cascata)
print(f"\n  → rho_l dal taglio   = {p1.risultati['taglio']['rho_l']:.5f}")
print(f"  → wk dalla fessur.  = {p1.risultati['fessurazione']['w_k']:.3f} mm")
print(f"  → delta M-N         = {p1.risultati['mmn']['delta_min_kNm']:.2f} kNm")


# ===========================================================================
# 3. TRAVE T1
# ===========================================================================

t1 = Trave(
    progetto = prog,
    nome     = "Trave T1",
    b    = 300,
    b_w  = 300,
    h    = 600,
    N_kN =   0.0,
    V_kN = 120.0,
    M_kNm= 280.0,
    phi_long   = 20.0,
    phi_staffe =  8.0,
    A_s = 0.0,
)

Armatura(As=1200.0)
ver.taglio(t1)
ver.fessurazione(t1, n_barre=4, w_lim=0.3)

# Esempio di cascata: la fessurazione usa sigma_s calcolata a partire
# dall'armatura già nota (default interno al metodo).
# Se invece si volesse passare sigma_s dalla verifica a flessione:
#   sigma_s_da_flessione = ...
#   ver.fessurazione(t1, sigma_s_MPa=sigma_s_da_flessione)


# ===========================================================================
# 4. SOLAIO S1
# ===========================================================================

s1 = SolaioElemento(
    progetto = prog,
    nome     = "Solaio S1",
    a        = 4000.0,   # luce x (mm)
    b_sol    = 8000.0,   # luce y (mm)
    t        = 150.0,    # spessore (mm)
    p        = 0.005,    # carico (MPa = N/mm²)
    # h1 e h2 default = c_nom dal progetto
    phi_long = 12.0,
    A_s = 0.0,
)

# 4a. Analisi piastra → calcola Mx, My, Mxy, armature Wood-Armer
#     mostra_grafici=False per girare senza finestre matplotlib
analisi_solaio(s1, mostra_grafici=False)

# 4b. Fessurazione solaio usando le armature calcolate
#     I risultati di analisi_piastra sono già in s1.risultati['analisi_piastra']
res_sol = s1.risultati["analisi_piastra"]
Asx_inf_max = float(np.max(res_sol["Asx_inf"]))
Asy_inf_max = float(np.max(res_sol["Asy_inf"]))

ver.fessurazione(s1,
                 Asx=Asx_inf_max,
                 Asy=Asy_inf_max,
                 phi_barre=12.0,
                 w_lim=0.3)

# Cascata: armature Wood-Armer calcolate nell'analisi → usate in fessurazione
print(f"\n  → Asx_inf max (W-A) = {Asx_inf_max:.1f} mm²/m")
print(f"  → wk fessurazione   = {s1.risultati['fessurazione']['w_k']:.3f} mm")


# ===========================================================================
# 5. RIEPILOGO FINALE
# ===========================================================================

print("\n" + "=" * 55)
print(" RIEPILOGO VERIFICHE ".center(55, "="))
print("=" * 55)

elementi = [
    ("Pilastro P1", p1, ["taglio", "mmn", "fessurazione"]),
    ("Trave T1",    t1, ["taglio", "fessurazione"]),
    ("Solaio S1",   s1, ["fessurazione"]),
]

for nome_el, el, chiavi in elementi:
    print(f"\n  {nome_el}")
    for chiave in chiavi:
        res = el.risultati.get(chiave)
        if res is None:
            print(f"    {chiave:20s} : non eseguita")
        else:
            ok = res.get("verificato", None)
            stato = "[OK]" if ok else "[X] " if ok is not None else "[--]"
            print(f"    {chiave:20s} : {stato}")

print("\n" + "=" * 55)
