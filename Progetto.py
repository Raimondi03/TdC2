from Materiale import CLS, ACC
from Copriferro import CalcoloCopriferro


class Progetto:
    """
    Contenitore centralizzato del progetto strutturale.
    Definisce una volta sola i materiali, il copriferro e i parametri globali.
    Tutti gli elementi strutturali vi fanno riferimento.

    Uso:
        prog = Progetto(
            cls=CLS("C32/40"),
            acc=ACC("B450C"),
            copriferro=CalcoloCopriferro(Classe_Esposizione="XC3", Classe_Strutturale="S4")
        )
        prog.descrivi()
    """

    def __init__(self,
                 cls: CLS,
                 acc: ACC,
                 copriferro: CalcoloCopriferro,
                 nome: str = "Progetto Strutturale"):

        self.nome = nome
        self.cls = cls
        self.acc = acc
        self._copriferro_calc = copriferro

        # Copriferro nominale calcolato una volta sola e disponibile a tutti gli elementi
        self.c_nom: float = copriferro.get_Copriferro()

    def descrivi(self):
        """Stampa un riepilogo dei parametri di progetto."""
        print("=" * 55)
        print(f" {self.nome} ".center(55, "="))
        print("=" * 55)
        print(f"  Calcestruzzo : {self.cls.name}")
        print(f"    fck  = {self.cls.f_ck:.1f} MPa")
        print(f"    fcd  = {self.cls.f_cd():.2f} MPa")
        print(f"    fctm = {self.cls.f_ctm():.2f} MPa")
        print(f"    Ecm  = {self.cls.E_cm():.0f} MPa")
        print(f"    ν    = {self.cls.v}")
        print(f"  Acciaio      : {self.acc.name}")
        print(f"    fyk  = {self.acc.f_yk:.0f} MPa")
        print(f"    fyd  = {self.acc.f_yd():.2f} MPa")
        print(f"    Es   = {self.acc.E_s:.0f} MPa")
        print(f"  Copriferro nominale : {self.c_nom:.1f} mm")
        print("=" * 55)
