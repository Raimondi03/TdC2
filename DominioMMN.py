import numpy as np
from scipy.optimize import brentq

# ===========================================================================
# 1. LEGAMI COSTITUTIVI
# Convenzione segni: Compressione < 0 , Trazione > 0
# ===========================================================================

def sigma_calcestruzzo(eps,
                       eps_c1=-0.0015, sig_c1=-15.0,
                       eps_c2=-0.002,  sig_c2=-20.0,
                       eps_cu=-0.0035):
    """Legame trilineare CLS compresso; trazione = 0."""
    sig = np.zeros_like(eps)
    mask1 = (eps <= 0)    & (eps > eps_c1)
    mask2 = (eps <= eps_c1) & (eps > eps_c2)
    mask3 = (eps <= eps_c2) & (eps >= eps_cu)
    sig[mask1] = eps[mask1] * (sig_c1 / eps_c1)
    sig[mask2] = sig_c1 + (eps[mask2] - eps_c1) * ((sig_c2 - sig_c1) / (eps_c2 - eps_c1))
    sig[mask3] = sig_c2
    return sig


def sigma_acciaio(eps, Es=200000.0, fyd=391.0, eps_su=0.04):
    """Legame elasto-plastico perfetto."""
    eps_yd = fyd / Es
    sig = np.zeros_like(eps)
    mask_el = np.abs(eps) <= eps_yd
    mask_pl = (np.abs(eps) > eps_yd) & (np.abs(eps) <= eps_su)
    sig[mask_el] = eps[mask_el] * Es
    sig[mask_pl] = np.sign(eps[mask_pl]) * fyd
    return sig


# ===========================================================================
# 2. DISCRETIZZAZIONE SEZIONE
# ===========================================================================

def crea_sezione(b, h, num_fibre_y=50, num_fibre_x=50):
    """Griglia di fibre CLS. Ritorna matrice [N_fibre × 4]: [1, y, x, area]."""
    y_coords = np.linspace(-h / 2, h / 2, num_fibre_y)
    x_coords = np.linspace(-b / 2, b / 2, num_fibre_x)
    Xg, Yg = np.meshgrid(x_coords, y_coords)
    area_fibra = (b / num_fibre_x) * (h / num_fibre_y)
    return np.column_stack((
        np.ones(Xg.size),
        Yg.ravel(), Xg.ravel(),
        np.full(Xg.size, area_fibra)
    ))


# Globali aggiornate da verifica_sezione_mmn ad ogni chiamata
_fibre_cls    = crea_sezione(b=400, h=500)
_barre_acciaio = np.array([
    [1, -150, -100, 4 * np.pi * 12**2 / 4],
    [1, -150,  100, 4 * np.pi * 12**2 / 4],
    [1,  150, -100, 4 * np.pi * 12**2 / 4],
    [1,  150,  100, 4 * np.pi * 12**2 / 4],
])


# ===========================================================================
# 3. INTEGRAZIONE
# ===========================================================================

def calcola_sforzi(eps_0, chi_x, chi_y, fyd=391.0, Es=200000.0, eps_su=0.04):
    v = np.array([eps_0, chi_x, chi_y])
    eps_cls = _fibre_cls[:, :3] @ v
    sig_cls = sigma_calcestruzzo(eps_cls)
    f_cls   = sig_cls * _fibre_cls[:, 3]

    eps_acc = _barre_acciaio[:, :3] @ v
    sig_acc = sigma_acciaio(eps_acc, Es=Es, fyd=fyd, eps_su=eps_su)
    f_acc   = sig_acc * _barre_acciaio[:, 3]

    N  = np.sum(f_cls) + np.sum(f_acc)
    Mx = np.sum(f_cls * _fibre_cls[:, 1])    + np.sum(f_acc * _barre_acciaio[:, 1])
    My = np.sum(f_cls * _fibre_cls[:, 2])    + np.sum(f_acc * _barre_acciaio[:, 2])
    return N, Mx, My, np.min(eps_cls), np.max(eps_acc)


# ===========================================================================
# 4. SOLUTORE
# ===========================================================================

def trova_equilibrio_N(N_target, chi_x, chi_y, fyd=391.0, Es=200000.0, eps_su=0.04):
    def res(eps_0):
        return calcola_sforzi(eps_0, chi_x, chi_y, fyd, Es, eps_su)[0] - N_target
    try:
        return brentq(res, -0.05, 0.05)
    except ValueError:
        return None


def calcola_momento_massimo(N_target, dir_x=True,
                             fyd=391.0, Es=200000.0, eps_su=0.04,
                             lim_eps_cu=-0.0035):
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
            break
        Mx_max, My_max = Mx, My
    return Mx_max if dir_x else My_max


# ===========================================================================
# 5. FUNZIONE ESPORTABILE
# ===========================================================================

def verifica_sezione_mmn(b, h, N_sd, Mx_sd, My_sd,
                          fyd=391.0, Es=200000.0, eps_su=0.04,
                          c_nom=40.0, Area_barra=None):
    """
    Verifica a pressoflessione deviata.

    Parametri
    ----------
    b, h       : dimensioni sezione (mm)
    N_sd       : sforzo normale di progetto (N)
    Mx_sd, My_sd : momenti di progetto (N·mm)
    fyd        : resistenza acciaio (MPa)
    Es         : modulo elastico acciaio (MPa)
    eps_su     : deformazione ultima acciaio
    c_nom      : copriferro nominale (mm)
    Area_barra : area singola barra (mm²); default 4·π·10² (4 fi20)

    Ritorna: delta minimo (N·mm) — positivo → sezione verificata
    """
    global _fibre_cls, _barre_acciaio

    _fibre_cls = crea_sezione(b=b, h=h)

    if Area_barra is None:
        Area_barra = 4 * np.pi * 10**2   # 4 fi20

    _barre_acciaio = np.array([
        [1, -h / 2 + c_nom, -b / 2 + c_nom, Area_barra],
        [1, -h / 2 + c_nom,  b / 2 - c_nom, Area_barra],
        [1,  h / 2 - c_nom, -b / 2 + c_nom, Area_barra],
        [1,  h / 2 - c_nom,  b / 2 - c_nom, Area_barra],
    ])

    print(f"    N_sd  = {N_sd / 1000:.2f} kN")

    Mx_res   = calcola_momento_massimo(N_sd, dir_x=True,  fyd=fyd, Es=Es, eps_su=eps_su)
    Delta_Mx = Mx_res - abs(Mx_sd)
    print(f"    Mx_Rd = {Mx_res / 1e6:.2f} kNm | Mx_Ed = {abs(Mx_sd) / 1e6:.2f} kNm")

    My_res   = calcola_momento_massimo(N_sd, dir_x=False, fyd=fyd, Es=Es, eps_su=eps_su)
    Delta_My = My_res - abs(My_sd)
    print(f"    My_Rd = {My_res / 1e6:.2f} kNm | My_Ed = {abs(My_sd) / 1e6:.2f} kNm")

    min_delta = min(Delta_Mx, Delta_My)
    asse = "X" if min_delta == Delta_Mx else "Y"

    if min_delta < 0:
        print(f"    [X]  NON VERIFICATO sull'asse {asse}: Δ = {min_delta / 1e6:.2f} kNm")
    else:
        print(f"    [OK] VERIFICATO. Margine min asse {asse}: Δ = {min_delta / 1e6:.2f} kNm")

    return min_delta


if __name__ == "__main__":
    verifica_sezione_mmn(400, 500, -500000, 40e6, 15e6)
