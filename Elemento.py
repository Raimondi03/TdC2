import numpy as np
from Progetto import Progetto
from Armatura import Armatura


# ===========================================================================
# CLASSE BASE
# ===========================================================================

class ElementoStrutturale:
    """
    Classe base per tutti gli elementi strutturali.

    Ogni elemento:
      - conosce il Progetto (→ materiali, copriferro)
      - ha una geometria (b, h, d calcolato automaticamente)
      - ha le sue sollecitazioni di progetto
      - accumula i risultati delle verifiche in self.risultati

    Parametri
    ----------
    progetto   : Progetto
    nome       : str  — etichetta libera (es. "Pilastro P1")
    b          : float  — larghezza sezione (mm)
    b_w        : float  — larghezza anima (mm), default = b
    h          : float  — altezza sezione (mm)
    phi_long   : float  — diametro barre longitudinali (mm), usato per calcolo d
    phi_staffe : float  — diametro staffe (mm), usato per calcolo d
    A_s        : float  — area armatura longitudinale (mm²), 0 se da progettare
    sollecitazioni : np.ndarray  — [N_kN, V_kN, M_kNm]
                      N < 0 → compressione
    """

    def __init__(self,
                 progetto: Progetto,
                 nome: str,
                 b: float,
                 h: float,
                 phi_long: float = 20.0,
                 phi_staffe: float = 8.0,
                 b_w: float = None,
                 A_s: float = 0.0,
                 sollecitazioni: np.ndarray = None):

        self.progetto = progetto
        self.nome = nome

        # Geometria
        self.b = b
        self.b_w = b_w if b_w is not None else b
        self.h = h
        self.phi_long = phi_long
        self.phi_staffe = phi_staffe

        # Altezza utile: h - copriferro nominale - staffe - metà barra
        self.d = h - progetto.c_nom - phi_staffe - phi_long / 2

        # Armatura
        self.armatura = Armatura(As_inf=A_s)

        # Sollecitazioni [N kN, V kN, M kNm]
        self.sollecitazioni = sollecitazioni if sollecitazioni is not None \
            else np.zeros(3)

        # Dizionario risultati: ogni verifica vi salva il suo dizionario
        self.risultati: dict = {}

    # ------------------------------------------------------------------
    # Accesso rapido ai materiali e al copriferro dal progetto
    # ------------------------------------------------------------------
    @property
    def cls(self):
        return self.progetto.cls

    @property
    def acc(self):
        return self.progetto.acc

    @property
    def c_nom(self):
        return self.progetto.c_nom
    
    @property
    def A_s(self) -> float:
        """Compatibilità con le verifiche uniassiali — usa As o max(Asx, Asy)"""
        return self.armatura.A_s_trazione

    # ------------------------------------------------------------------
    # Utilità
    # ------------------------------------------------------------------
    def intestazione(self):
        print(f"\n{'─'*55}")
        print(f"  {self.nome}  |  b={self.b} h={self.h} d={self.d:.1f} mm  "
              f"|  As={self.A_s:.0f} mm²")
        print(f"  N={self.sollecitazioni[0]:.1f} kN  "
              f"V={self.sollecitazioni[1]:.1f} kN  "
              f"M={self.sollecitazioni[2]:.1f} kNm")
        print(f"{'─'*55}")

    def aggiorna_armatura(self, armatura: 'Armatura'):
        """Aggiorna l'armatura (output del progetto → input verifica)."""
        self.armatura = armatura
        print(f"  [{self.nome}] Armatura aggiornata: {armatura!r}")


# ===========================================================================
# PILASTRO
# ===========================================================================

class Pilastro(ElementoStrutturale):
    """
    Pilastro rettangolare / quadrato.
    Sollecitazioni attese: pressoflessione (N, Mx) ± taglio.

    Parametri aggiuntivi
    --------------------
    My_kNm : float  — momento attorno all'asse debole (default 0)
    """

    def __init__(self,
                 progetto: Progetto,
                 nome: str,
                 b: float,
                 h: float,
                 N_kN: float,
                 V_kN: float,
                 M_kNm: float,
                 My_kNm: float = 0.0,
                 phi_long: float = 20.0,
                 phi_staffe: float = 8.0,
                 A_s: float = 0.0):

        super().__init__(progetto, nome, b, h,
                         phi_long=phi_long,
                         phi_staffe=phi_staffe,
                         b_w=b,
                         A_s=A_s,
                         sollecitazioni=np.array([N_kN, V_kN, M_kNm]))
        self.My_kNm = My_kNm
        self.tipo = "Pilastro"


# ===========================================================================
# TRAVE
# ===========================================================================

class Trave(ElementoStrutturale):
    """
    Trave rettangolare o a T/L.

    Parametri aggiuntivi
    --------------------
    b_eff : float  — larghezza efficace soletta (mm), None → sezione rettangolare
    h_f   : float  — spessore soletta (mm), usato solo se b_eff è definito
    """

    def __init__(self,
                 progetto: Progetto,
                 nome: str,
                 b: float,
                 h: float,
                 b_w: float,
                 N_kN: float,
                 V_kN: float,
                 M_kNm: float,
                 phi_long: float = 20.0,
                 phi_staffe: float = 8.0,
                 b_eff: float = None,
                 h_f: float = None,
                 A_s: float = 0.0):

        super().__init__(progetto, nome, b, h,
                         phi_long=phi_long,
                         phi_staffe=phi_staffe,
                         b_w=b_w,
                         A_s=A_s,
                         sollecitazioni=np.array([N_kN, V_kN, M_kNm]))
        self.b_eff = b_eff
        self.h_f = h_f
        self.tipo = "Trave"


# ===========================================================================
# SOLAIO (elemento piastra)
# ===========================================================================

class SolaioElemento(ElementoStrutturale):
    """
    Solaio piastra bidirezionale su 4 appoggi.

    Parametri aggiuntivi
    --------------------
    a     : float  — luce direzione x (mm)
    b_sol : float  — luce direzione y (mm)  [distinto da b della sezione base]
    t     : float  — spessore (mm)  [= h della sezione base]
    p     : float  — carico distribuito (MPa = N/mm²)
    h1    : float  — copriferro inf armatura (mm), default = c_nom
    h2    : float  — copriferro sup armatura (mm), default = c_nom
    """

    def __init__(self,
                 progetto: Progetto,
                 nome: str,
                 a: float,
                 b_sol: float,
                 t: float,
                 p: float,
                 h1: float = None,
                 h2: float = None,
                 phi_long: float = 12.0):

        c = progetto.c_nom
        h1 = h1 if h1 is not None else c
        h2 = h2 if h2 is not None else c

        # La sezione base usa: b=a (luce x), h=t (spessore)
        super().__init__(progetto, nome,
                         b=a, h=t,
                         phi_long=phi_long,
                         phi_staffe=0.0,
                         b_w=a,
                         A_s=0.0,
                         sollecitazioni=np.zeros(3))

        self.a = a
        self.b_sol = b_sol
        self.t = t
        self.p = p
        self.h1 = h1
        self.h2 = h2
        # Altezza utile piastra: t - copriferro medio
        self.d = t - h1 / 2 - h2 / 2
        self.tipo = "Solaio"
