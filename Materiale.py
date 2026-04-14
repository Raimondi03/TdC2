import numpy as np

class Materiale:
    def __init__(self, name: str):
        self.name: str = name.upper()
        if not (self.name.startswith('C') or self.name.startswith('B')):
            raise ValueError("Il nome del materiale deve iniziare con 'C' per calcestruzzo o 'B' per acciaio.")
        if self.name.startswith('C') and '/' not in self.name:
            raise ValueError("Il nome del calcestruzzo deve essere nel formato 'Cxx/yy' (es. 'C30/35').")
        if self.name.startswith('B') and not self.name.endswith('C'):
            raise ValueError("Il nome dell'acciaio deve essere nel formato 'BxxxC' (es. 'B450C').")
        if self.name.startswith('C'):
            try:
                f_ck = float(self.name.split('/')[0][1:])
                if f_ck <= 0:
                    raise ValueError("fck deve essere positivo.")
            except ValueError:
                raise ValueError("Formato calcestruzzo non valido. Usa 'Cxx/yy' (es. 'C30/35').")
        if self.name.startswith('B'):
            try:
                f_yk = float(''.join(filter(str.isdigit, self.name)))
                if f_yk <= 0:
                    raise ValueError("fyk deve essere positivo.")
            except ValueError:
                raise ValueError("Formato acciaio non valido. Usa 'BxxxC' (es. 'B450C').")


class CLS(Materiale):
    def __init__(self, name: str, soletta: bool = False, sismico: bool = False):
        super().__init__(name)
        self.soletta = soletta
        self.sismico = sismico
        self.peso_specifico: float = 24.0           # kN/m³
        self.f_ck: float = float(self.name.split('/')[0][1:])
        self.f_cm: float = self.f_ck + 8
        self.gamma_c: float = 1.5
        self.alpha_cc: float = 0.85
        self.v: float = 0.15                        # Coefficiente di Poisson

    def E_cm(self) -> float:
        """Modulo elastico medio (MPa) — EN 1992-1-1 §3.1.3"""
        return 22000 * (self.f_cm / 10) ** 0.3

    def f_cd(self) -> float:
        """Resistenza di progetto a compressione (MPa)"""
        return (self.alpha_cc * self.f_ck) / self.gamma_c

    def f_ctm(self) -> float:
        """Resistenza media a trazione (MPa)"""
        if self.f_ck <= 50:
            return 0.30 * (self.f_ck ** (2 / 3))
        else:
            return 2.12 * np.log(1 + self.f_cm / 10)

    def f_ctd(self) -> float:
        """Resistenza di progetto a trazione (MPa)"""
        return self.f_ctm() / self.gamma_c

    def f_ctm_percentile(self, percentile: float) -> float:
        if percentile == 5:
            return self.f_ctm() * 0.70
        elif percentile == 95:
            return self.f_ctm() * 1.30
        raise ValueError("Il percentile deve essere 5 o 95.")

    def f_ctd_percentile(self, percentile: float) -> float:
        return self.f_ctm_percentile(percentile) / self.gamma_c

    def f_cfm(self) -> float:
        """Resistenza media a flessione (MPa)"""
        return 1.2 * self.f_ctm()

    def LegameCostitutivo(self):
        """Ritorna (epsilon_c2, epsilon_cu) secondo NTC2018"""
        if self.f_ck <= 50:
            return 2.0e-3, 3.5e-3
        else:
            eps_cu = 2.6e-3 + 3.5e-3 * ((90 - self.f_ck) / 100) ** 4
            eps_c2 = 0.2 * self.f_ck
            return eps_c2, eps_cu


class ACC(Materiale):
    def __init__(self, name: str):
        super().__init__(name)
        self.tipo: str = "ACC"
        self.peso_specifico: float = 78.5           # kN/m³
        self.f_yk: float = float(''.join(filter(str.isdigit, self.name)))
        self.gamma_s: float = 1.15
        self.E_s: float = 200000.0                  # MPa — NTC2018 §11.3.2
        self.eps_su: float = 0.04                   # Deformazione ultima acciaio

    def f_yd(self) -> float:
        """Resistenza di progetto a trazione (MPa)"""
        return self.f_yk / self.gamma_s

    def eps_yd(self) -> float:
        """Deformazione di snervamento"""
        return self.f_yd() / self.E_s


if __name__ == "__main__":
    cls = CLS("C30/35")
    acc = ACC("B450C")
    print(f"CLS: fck={cls.f_ck}, fcd={cls.f_cd():.2f}, fctm={cls.f_ctm():.2f}, Ecm={cls.E_cm():.0f} MPa")
    print(f"ACC: fyk={acc.f_yk}, fyd={acc.f_yd():.2f}, Es={acc.E_s:.0f} MPa")
