class CalcoloCopriferro:
    """
    Calcolo del copriferro nominale secondo EN 1992-1-1 §4.4.1 / NTC2018.
    """
    def __init__(self,
                 dim_max_inerti: float = 32.0,
                 disp_barre: str = "isolate",
                 nB: int = 1,
                 phi: float = 20.0,
                 Classe_Esposizione: str = "XC3",
                 Classe_Strutturale: str = "S4",
                 C_dur_gamma: float = 0.0,
                 C_dur_st: float = 0.0,
                 C_dur_add: float = 0.0,
                 Copriferro_Deviazione: float = 10.0):

        self.dim_max_inerti = dim_max_inerti
        self.disp_barre = disp_barre
        self.nB = nB
        self.phi = phi
        self.Classe_Esposizione = Classe_Esposizione
        self.Classe_Strutturale = Classe_Strutturale
        self.C_dur_gamma = C_dur_gamma
        self.C_dur_st = C_dur_st
        self.C_dur_add = C_dur_add
        self.Copriferro_Deviazione = Copriferro_Deviazione

    def C_min_b(self) -> float:
        """Copriferro minimo per aderenza (mm)"""
        phi_n = self.phi if self.disp_barre == "isolate" else self.phi * self.nB ** 0.5
        if phi_n > 55.0:
            phi_n = 55.0
        if self.dim_max_inerti > 32.0:
            phi_n += 5.0
        return phi_n

    def C_min_dur(self) -> float:
        """Copriferro minimo per durabilità (mm)"""
        TABLE = {
            "S1": {"X0": 10, "XC1": 10, "XC2/XC3": 10, "XC4": 15, "XD1/XS1": 20, "XD2/XS2": 25, "XD3/XS3": 30},
            "S2": {"X0": 10, "XC1": 10, "XC2/XC3": 15, "XC4": 20, "XD1/XS1": 25, "XD2/XS2": 30, "XD3/XS3": 35},
            "S3": {"X0": 10, "XC1": 10, "XC2/XC3": 20, "XC4": 25, "XD1/XS1": 30, "XD2/XS2": 35, "XD3/XS3": 40},
            "S4": {"X0": 10, "XC1": 15, "XC2/XC3": 25, "XC4": 30, "XD1/XS1": 35, "XD2/XS2": 40, "XD3/XS3": 45},
            "S5": {"X0": 15, "XC1": 20, "XC2/XC3": 30, "XC4": 35, "XD1/XS1": 40, "XD2/XS2": 45, "XD3/XS3": 50},
            "S6": {"X0": 20, "XC1": 25, "XC2/XC3": 35, "XC4": 40, "XD1/XS1": 45, "XD2/XS2": 50, "XD3/XS3": 55},
        }
        ALIAS = {
            "XC2": "XC2/XC3", "XC3": "XC2/XC3",
            "XD1": "XD1/XS1", "XS1": "XD1/XS1",
            "XD2": "XD2/XS2", "XS2": "XD2/XS2",
            "XD3": "XD3/XS3", "XS3": "XD3/XS3",
        }
        sc = self.Classe_Strutturale.upper().strip()
        ec = self.Classe_Esposizione.upper().strip().replace(" ", "")
        ec = ALIAS.get(ec, ec)
        if sc not in TABLE or ec not in TABLE[sc]:
            raise ValueError(f"Classe Strutturale '{sc}' o Esposizione '{ec}' non valida.")
        return TABLE[sc][ec]

    def Copriferro_Minimo(self) -> float:
        C_hat = self.C_min_dur() + self.C_dur_gamma - self.C_dur_st - self.C_dur_add
        return max(self.C_min_b(), C_hat, 10.0)

    def get_Copriferro(self) -> float:
        """Copriferro nominale = minimo + deviazione (mm)"""
        return self.Copriferro_Minimo() + self.Copriferro_Deviazione
