import numpy as np
import matplotlib.pyplot as plt
from Elemento import SolaioElemento
from Armatura import Armatura


# ===========================================================================
# FUNZIONE DI PLOT (invariata, X e Y ora passate come argomenti)
# ===========================================================================

def plot_results(X, Y, grandezze, mode='3d', scala=1.0, cols=None):
    """
    Plotta una lista di grandezze scalari definite sulla griglia (X, Y).

    grandezze : list of (data, nome, colormap, unità)
    mode      : '3d' | '2d'
    scala     : fattore moltiplicativo applicato ai dati prima del plot
    cols      : numero di colonne (default = len(grandezze))
    """
    n = len(grandezze)
    cols = cols or n
    rows = int(np.ceil(n / cols))

    kw = {'projection': '3d'} if mode == '3d' else {}
    fig, axs = plt.subplots(rows, cols,
                            figsize=(6 * cols, 5 * rows + (1 if mode == '3d' else 0)),
                            subplot_kw=kw, squeeze=False)
    fig.subplots_adjust(wspace=0.35, hspace=0.4)

    for idx, (data, nome, cmap, um) in enumerate(grandezze):
        r, c = divmod(idx, cols)
        ax = axs[r][c]
        z = data * scala

        if mode == '3d':
            surf = ax.plot_surface(X / 1000, Y / 1000, z,
                                   cmap=cmap, edgecolor='none', antialiased=True)
            ax.view_init(elev=30, azim=-45)
            ax.set_xlabel("a [m]", fontsize=10, fontweight='bold')
            ax.set_ylabel("b [m]", fontsize=10, fontweight='bold')
            ax.zaxis.set_rotate_label(False)
            ax.set_zlabel(f"{nome}\n{um}", fontsize=8, fontweight='bold',
                          rotation=90, labelpad=12)
            for pane in [ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane]:
                pane.fill = False
                pane.set_edgecolor('black')
            cbar = fig.colorbar(surf, ax=ax, shrink=0.45, aspect=14, pad=0.25)
        else:
            cf = ax.contourf(X / 1000, Y / 1000, z, levels=20, cmap=cmap)
            ax.set_aspect('equal')
            ax.set_xlabel("a [m]", fontsize=10, fontweight='bold')
            ax.set_ylabel("b [m]", fontsize=10, fontweight='bold')
            cbar = fig.colorbar(cf, ax=ax, label=f"{nome} {um}", shrink=0.7)

        ax.set_title(f"{nome}\n{um}", fontsize=11, fontweight='bold', pad=10)
        cbar.outline.set_edgecolor('black')
        cbar.ax.tick_params(labelsize=8)

    for idx in range(n, rows * cols):
        r, c = divmod(idx, cols)
        axs[r][c].set_visible(False)

    plt.suptitle("", fontsize=1)
    plt.show()


# ===========================================================================
# ANALISI PRINCIPALE
# ===========================================================================

def analisi_solaio(solaio: SolaioElemento,
                   alpha: float = 0.15,
                   beta: float = 0.15,
                   appoggi: int = 4,
                   n_punti: int = 100,
                   mostra_grafici: bool = True) -> dict:
    """
    Esegue l'analisi completa del solaio piastra con il metodo di Levy
    (serie trigonometriche doppie su piastra su 4 appoggi semplici).

    Parametri
    ----------
    solaio        : SolaioElemento — geometria e materiale dal progetto
    alpha, beta   : coefficienti di distribuzione del carico
    appoggi       : numero di appoggi (default 4)
    n_punti       : punti della griglia di calcolo per lato
    mostra_grafici: se True mostra tutti i plot matplotlib

    Ritorna
    -------
    dict con campi: W, Mx, My, Mxy, Tx, Ty, TxK, TyK,
                    Asx_inf, Asy_inf, Asx_sup, Asy_sup,
                    As_sup_el, As_inf_el, X, Y
    Salva in solaio.risultati['analisi_piastra'] lo stesso dict.
    """
    solaio.intestazione()
    print("  ▶ ANALISI PIASTRA (Metodo di Levy)")

    # --- Lettura parametri dal SolaioElemento ---
    E   = solaio.cls.E_cm()   # modulo elastico dal progetto
    v   = solaio.cls.v        # coeff. Poisson dal progetto
    a   = solaio.a
    b   = solaio.b_sol
    t   = solaio.t
    p   = solaio.p
    h1  = solaio.h1
    h2  = solaio.h2
    d   = solaio.d
    fyd = solaio.acc.f_yd()   # resistenza acciaio dal progetto

    fattore_appoggi = 1 / appoggi
    pi = np.pi
    eps = 1e-10   # evita divisione per zero

    def cot(x):
        return np.cos(x) / (np.sin(x) + eps)

    # --- Rigidezza flessionale ---
    D = (E * t**3) / (12 * (1 - v**2))
    C = p / (D * pi**4)

    # --- Griglia di calcolo ---
    x_range = np.linspace(-a / 2, a / 2, n_punti)
    y_range = np.linspace(-b / 2, b / 2, n_punti)
    X, Y = np.meshgrid(x_range, y_range)

    # --- Inizializzazione matrici ---
    W = np.zeros_like(X)
    d2wdx2   = np.zeros_like(X)
    d2wdy2   = np.zeros_like(X)
    d2wdxdy  = np.zeros_like(X)
    d3wdx3   = np.zeros_like(X)
    d3wdy3   = np.zeros_like(X)
    d3wdxdy2 = np.zeros_like(X)
    d3wdx2dy = np.zeros_like(X)

    max_mn = 100

    # Somma 1: solo m
    for m in range(1, max_mn + 1):
        Am = (1 / m**4) * (np.sin(m * pi * alpha) / (m * pi * alpha))
        W        += (2 * a**4 * Am) * (1 - np.cos(m * pi * X / a))
        d2wdx2   += (2 * a**4 * Am) * (m * pi / a)**2 * np.cos(m * pi * X / a)
        d3wdx3   += (-2 * a**4 * Am) * (m * pi / a)**3 * np.sin(m * pi * X / a)

    # Somma 2: solo n
    for n in range(1, max_mn + 1):
        An = (1 / n**4) * (np.sin(n * pi * beta) / (n * pi * beta))
        W        += (2 * b**4 * An) * (1 - np.cos(n * pi * Y / b))
        d2wdy2   += (2 * b**4 * An) * (n * pi / b)**2 * np.cos(n * pi * Y / b)
        d3wdy3   += (-2 * b**4 * An) * (n * pi / b)**3 * np.sin(n * pi * Y / b)

    # Somma 3: doppia m, n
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

    # --- Costanti finali ---
    fc = fattore_appoggi * C
    W       *= fc
    Xx       = -(d2wdx2   * fc)
    Xy       = -(d2wdy2   * fc)
    Xxy      = -(d2wdxdy  * fc)
    d3wdx3   *= C
    d3wdy3   *= C
    d3wdxdy2 *= C
    d3wdx2dy *= C

    # --- Sollecitazioni ---
    Mx  = D * (Xx + v * Xy)
    My  = D * (v * Xx + Xy)
    Mxy = D * (1 - v) * Xxy
    Tx  = -D * (d3wdx3   + (2 - v) * d3wdxdy2)
    Ty  = -D * ((2 - v) * d3wdx2dy + d3wdy3)
    TxK = -D * (d3wdx3   + v * d3wdxdy2)
    TyK = -D * (v * d3wdx2dy + d3wdy3)

    # --- Progetto con metodo elastico ---
    M1    = (Mx + My) / 2 + np.sqrt(((Mx - My) / 2)**2 + Mxy**2)
    M2    = (Mx + My) / 2 - np.sqrt(((Mx - My) / 2)**2 + Mxy**2)
    theta = 0.5 * np.arctan2(2 * Mxy, (Mx - My))
    N1    = M1 / d
    N2    = M2 / d

    alpha_range_1 = np.linspace(0, 45, 100)
    n_a = len(alpha_range_1)
    Z1 = np.zeros((n_a, n_punti, n_punti))
    Z2 = np.zeros((n_a, n_punti, n_punti))
    Db = np.zeros((n_a, n_punti, n_punti))
    for k, a_deg in enumerate(alpha_range_1):
        al = np.deg2rad(a_deg)
        Z1[k] = N1 + ((N1 - N2) / 2) * (1 - np.tan(al)) * np.sin(2 * al)
        Z2[k] = N2 + ((N1 - N2) / 2) * (1 - np.tan(al)) * np.sin(2 * al)
        Db[k] = (N1 - N2) * np.sin(2 * al)

    Z_sup = np.maximum(-Z1, 0) + np.maximum(-Z2, 0)
    Z_inf = np.maximum(Z1, 0)  + np.maximum(Z2, 0)
    As_sup_el = (np.max(Z_sup, axis=0) + np.max(np.abs(Db), axis=0) / 2) / fyd * 1000
    As_inf_el = (np.max(Z_inf, axis=0) + np.max(np.abs(Db), axis=0) / 2) / fyd * 1000

    # --- Armature Wood-Armer ---
    z_arm = 0.9 * d
    Mux_inf = np.maximum(0, Mx + np.abs(Mxy))
    Muy_inf = np.maximum(0, My + np.abs(Mxy))
    Mux_sup = np.where(Mx < -np.abs(Mxy), np.abs(Mx - np.abs(Mxy)), 0)
    Muy_sup = np.where(My < -np.abs(Mxy), np.abs(My - np.abs(Mxy)), 0)

    Asx_inf = (Mux_inf / (fyd * z_arm)) * 1000
    Asy_inf = (Muy_inf / (fyd * z_arm)) * 1000
    Asx_sup = (Mux_sup / (fyd * z_arm)) * 1000
    Asy_sup = (Muy_sup / (fyd * z_arm)) * 1000

    print(f"    As_sup (el.) max = {np.max(As_sup_el):.1f} mm²/m")
    print(f"    As_inf (el.) max = {np.max(As_inf_el):.1f} mm²/m")
    print(f"    Asx_inf (W-A) max = {np.max(Asx_inf):.1f} mm²/m  |  "
          f"Asy_inf max = {np.max(Asy_inf):.1f} mm²/m")
    print(f"    Asx_sup (W-A) max = {np.max(Asx_sup):.1f} mm²/m  |  "
          f"Asy_sup max = {np.max(Asy_sup):.1f} mm²/m")

    # --- Raccolta risultati ---
    res = {
        "W": W, "Mx": Mx, "My": My, "Mxy": Mxy,
        "Tx": Tx, "Ty": Ty, "TxK": TxK, "TyK": TyK,
        "Xx": Xx, "Xy": Xy, "Xxy": Xxy,
        "Asx_inf": Asx_inf, "Asy_inf": Asy_inf,
        "Asx_sup": Asx_sup, "Asy_sup": Asy_sup,
        "As_sup_el": As_sup_el, "As_inf_el": As_inf_el,
        "X": X, "Y": Y,
        "fyd": fyd, "d": d,
    }
    solaio.risultati["analisi_piastra"] = res

    # --- Grafici (opzionali) ---
    if mostra_grafici:
        plot_results(X, Y, [(W, "Superficie elastica w", "magma", "[mm]")],
                     mode='3d', scala=1e-3)

        plot_results(X, Y, [(Xx,  "Curvatura Xx",  "magma", "[m⁻¹]"),
                             (Xy,  "Curvatura Xy",  "magma", "[m⁻¹]"),
                             (Xxy, "Curvatura Xxy", "magma", "[m⁻¹]")],
                     mode='3d', scala=1e3)

        plot_results(X, Y, [(Mx,  "Momento Mx",  "plasma", "[kN·m/m]"),
                             (My,  "Momento My",  "plasma", "[kN·m/m]"),
                             (Mxy, "Momento Mxy", "plasma", "[kN·m/m]")],
                     mode='3d', scala=1e-3)

        plot_results(X, Y, [(Tx,  "Taglio Tx",          "plasma", "[N/mm]"),
                             (Ty,  "Taglio Ty",          "plasma", "[N/mm]"),
                             (TxK, "Taglio Kirchhoff TxK", "plasma", "[N/mm]"),
                             (TyK, "Taglio Kirchhoff TyK", "plasma", "[N/mm]")],
                     mode='3d', cols=2)

        plot_results(X, Y, [(As_sup_el, "As sup (elastico)", "viridis", "[mm²/m]"),
                             (As_inf_el, "As inf (elastico)", "viridis", "[mm²/m]")],
                     mode='3d')

        plot_results(X, Y, [(Asx_sup, "As sup - dir. x", "viridis", "[mm²/m]"),
                             (Asy_sup, "As sup - dir. y", "viridis", "[mm²/m]"),
                             (Asx_inf, "As inf - dir. x", "viridis", "[mm²/m]"),
                             (Asy_inf, "As inf - dir. y", "viridis", "[mm²/m]")],
                     mode='2d', cols=2)
    
    solaio.aggiorna_armatura(Armatura(
    Asx_inf=np.max(Asx_inf),
    Asy_inf=np.max(Asy_inf),
    Asx_sup=np.max(Asx_sup),
    Asy_sup=np.max(Asy_sup),
    ))

    return res
