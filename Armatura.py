class Armatura:
    """
    Contenitore per le armature longitudinali di una sezione.

    Supporta due modalità:
      - Uniassiale  (travi, pilastri): As_inf e As_sup
      - Biassiale   (solai, piastre) : Asx_inf, Asy_inf, Asx_sup, Asy_sup

    Tutti i valori sono in mm² (armatura totale) o mm²/m (armatura distribuita
    per i solai — la distinzione è a carico dell'utente).

    Uso
    ---
    # Trave / Pilastro
    arm = Armatura(As_inf=1200.0, As_sup=400.0)

    # Solaio (Wood-Armer o elastico)
    arm = Armatura(
        Asx_inf=542.0, Asy_inf=727.0,
        Asx_sup=200.0, Asy_sup=300.0
    )

    # Accesso unificato
    arm.A_s_trazione   → valore rilevante per le verifiche uniassiali
    arm.e_biassiale     → True se solaio
    """

    def __init__(self,
                 # --- uniassiale ---
                 As_inf: float = 0.0,   # armatura in zona tesa (inferiore per trave)
                 As_sup: float = 0.0,   # armatura in zona compressa / tesa superiore
                 # --- biassiale (solaio) ---
                 Asx_inf: float = 0.0,
                 Asy_inf: float = 0.0,
                 Asx_sup: float = 0.0,
                 Asy_sup: float = 0.0):

        # Uniassiale
        self.As_inf  = As_inf
        self.As_sup  = As_sup

        # Biassiale
        self.Asx_inf = Asx_inf
        self.Asy_inf = Asy_inf
        self.Asx_sup = Asx_sup
        self.Asy_sup = Asy_sup

    # ------------------------------------------------------------------
    # Proprietà di comodo
    # ------------------------------------------------------------------

    @property
    def e_biassiale(self) -> bool:
        """True se almeno uno dei valori biassiali è definito."""
        return any(v > 0 for v in
                   (self.Asx_inf, self.Asy_inf, self.Asx_sup, self.Asy_sup))

    @property
    def e_uniassiale(self) -> bool:
        return not self.e_biassiale

    @property
    def A_s_trazione(self) -> float:
        """
        Armatura tesa da usare nelle verifiche scalari (taglio, fessurazione).
        - Uniassiale → As_inf
        - Biassiale  → max tra le 4 componenti inferiori (direzione più sollecitata)
        """
        if self.e_biassiale:
            return max(self.Asx_inf, self.Asy_inf)
        return self.As_inf

    @property
    def A_s_totale_inf(self) -> float:
        """Armatura inferiore totale (uniassiale o somma biassiale)."""
        if self.e_biassiale:
            return self.Asx_inf + self.Asy_inf
        return self.As_inf

    @property
    def A_s_totale_sup(self) -> float:
        """Armatura superiore totale (uniassiale o somma biassiale)."""
        if self.e_biassiale:
            return self.Asx_sup + self.Asy_sup
        return self.As_sup

    # ------------------------------------------------------------------
    # Aggiornamento selettivo
    # ------------------------------------------------------------------

    def aggiorna_uniassiale(self, As_inf: float, As_sup: float = 0.0):
        """Aggiorna l'armatura uniassiale (es. dopo il progetto a flessione)."""
        self.As_inf = As_inf
        self.As_sup = As_sup

    def aggiorna_biassiale(self,
                           Asx_inf: float, Asy_inf: float,
                           Asx_sup: float, Asy_sup: float):
        """Aggiorna le 4 componenti biassiali (es. dopo Wood-Armer)."""
        self.Asx_inf = Asx_inf
        self.Asy_inf = Asy_inf
        self.Asx_sup = Asx_sup
        self.Asy_sup = Asy_sup

    # ------------------------------------------------------------------
    # Rappresentazione
    # ------------------------------------------------------------------

    def __repr__(self) -> str:
        if self.e_biassiale:
            return (f"Armatura(biassiale | "
                    f"Asx_inf={self.Asx_inf:.1f}  Asy_inf={self.Asy_inf:.1f}  "
                    f"Asx_sup={self.Asx_sup:.1f}  Asy_sup={self.Asy_sup:.1f} mm²/m)")
        return (f"Armatura(uniassiale | "
                f"As_inf={self.As_inf:.1f}  As_sup={self.As_sup:.1f} mm²)")

    def stampa(self):
        print(f"  {self!r}")
        if self.e_biassiale:
            print(f"    A_s_trazione (max inf) = {self.A_s_trazione:.1f} mm²/m")
            print(f"    A_s totale inf         = {self.A_s_totale_inf:.1f} mm²/m")
            print(f"    A_s totale sup         = {self.A_s_totale_sup:.1f} mm²/m")
        else:
            print(f"    A_s trazione (inf)     = {self.A_s_trazione:.1f} mm²")
            print(f"    A_s compressione (sup) = {self.As_sup:.1f} mm²")