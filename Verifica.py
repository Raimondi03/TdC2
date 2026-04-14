import numpy as np
from Elemento import ElementoStrutturale
from Armatura import Armatura


class Verifica:
    """
    Raccolta di metodi di verifica secondo NTC2018 / EN 1992-1-1.

    Ogni metodo:
      - riceve un ElementoStrutturale (Pilastro, Trave, SolaioElemento...)
      - legge da elemento.progetto i materiali e il copriferro
      - può leggere risultati di verifiche precedenti da elemento.risultati
      - salva i propri risultati in elemento.risultati[chiave]

    Uso tipico:
        ver = Verifica()
        ver.taglio(pilastro)
        ver.fessurazione(pilastro)   # può usare risultati['taglio'] se serve
    """

    # ------------------------------------------------------------------
    # VERIFICA A TAGLIO (senza armatura trasversale — NTC2018 §4.1.2.1)
    # ------------------------------------------------------------------
    def taglio(self, elemento: ElementoStrutturale) -> dict:
        """
        Verifica a taglio per elementi senza armatura a taglio.
        Legge: b_w, d, A_s, N, V dal elemento.
        Scrive: elemento.risultati['taglio']
        """
        elemento.intestazione()
        print("  ▶ VERIFICA A TAGLIO")

        b_w   = elemento.b_w
        d     = elemento.d
        A_s   = elemento.A_s
        f_ck  = elemento.cls.f_ck
        gamma_c = elemento.cls.gamma_c
        b     = elemento.b

        N_Ed = abs(elemento.sollecitazioni[0]) * 1000   # kN → N
        V_Ed = abs(elemento.sollecitazioni[1])           # già kN

        k = min(1 + np.sqrt(200 / d), 2.0) if d > 0 else 1.0
        nu_min = 0.035 * k ** 1.5 * f_ck ** 0.5
        rho_l = min(A_s / (b_w * d), 0.02) if (b_w * d) > 0 else 0.0

        if N_Ed > 0:
            A_c = b * d - A_s
            sigma_cp = min(N_Ed / A_c, 0.2 * f_ck) if A_c > 0 else 0.0
        else:
            sigma_cp = 0.0

        V_Rd_1 = (0.18 * k * (100 * rho_l * f_ck) ** (1/3) / gamma_c
                  + 0.15 * sigma_cp) * b_w * d / 1000
        V_Rd_2 = (nu_min + 0.15 * sigma_cp) * b_w * d / 1000
        V_Rd = max(V_Rd_1, V_Rd_2)

        verificato = V_Ed <= V_Rd
        stato = "[OK]" if verificato else "[X] "
        print(f"    k={k:.3f}  νmin={nu_min:.4f}  ρl={rho_l:.5f}  σcp={sigma_cp:.3f} MPa")
        print(f"    V_Rd1={V_Rd_1:.2f} kN  V_Rd2={V_Rd_2:.2f} kN  →  V_Rd={V_Rd:.2f} kN")
        print(f"    {stato} V_Ed={V_Ed:.2f} kN  {'≤' if verificato else '>'} V_Rd={V_Rd:.2f} kN")

        res = {
            "V_Ed": V_Ed, "V_Rd": V_Rd,
            "k": k, "rho_l": rho_l, "sigma_cp": sigma_cp,
            "nu_min": nu_min, "verificato": verificato,
        }
        elemento.risultati["taglio"] = res
        return res

    # ------------------------------------------------------------------
    # VERIFICA A FESSURAZIONE (NTC2018 §4.1.2.2 / EN 1992-1-1 §7.3)
    # ------------------------------------------------------------------
    def fessurazione(self, elemento: ElementoStrutturale,
                     n_barre: int = 4,
                     phi_barre: float = None,
                     sigma_s_MPa: float = None,
                     w_lim: float = 0.3) -> dict:
        """
        Verifica apertura fessure (EN 1992-1-1 §7.3 / NTC2018 §4.1.2.2).

        Parametri opzionali
        -------------------
        n_barre     : numero barre tese (per phi_eq)
        phi_barre   : diametro barre (mm); default = elemento.phi_long
        sigma_s_MPa : tensione nell'acciaio (MPa); se None → stimata da M/(As·z)
        w_lim       : limite apertura fessure (mm); default 0.3

        Armatura
        --------
        Letta da elemento.armatura (Armatura):
          - Uniassiale (trave/pilastro): usa arm.A_s_trazione, A_c_eff su larghezza b
          - Biassiale  (solaio)        : usa arm.Asx_inf e arm.Asy_inf su striscia 1 m,
                                         calcola rho_eff per entrambe le direzioni e
                                         prende la direzione critica (rho_eff minore)

        Scrive: elemento.risultati['fessurazione']
        """
        elemento.intestazione()
        print("  ▶ VERIFICA FESSURAZIONE")

        h   = elemento.h
        d   = elemento.d
        b   = elemento.b
        E_s = elemento.acc.E_s
        E_c = elemento.cls.E_cm()
        c   = elemento.c_nom
        phi_b = phi_barre if phi_barre is not None else elemento.phi_long

        # ------------------------------------------------------------------
        # ARMATURA EFFETTIVA e RHO_EFF — logica distinta per biassiale/uniassiale
        # ------------------------------------------------------------------
        arm: Armatura = elemento.armatura

        # Altezza efficace zona tesa (§7.3.2) — comune a entrambi i casi
        x = 0.0   # asse neutro approssimato; sostituire con valore da verifica flessione
        h_c_eff = min(2.5 * (h - d), (h - x) / 3, h / 2)

        if arm.e_biassiale:
            # Solaio / piastra: armatura in mm²/m su striscia di 1 m
            # A_c_eff riferita alla stessa striscia da 1000 mm di larghezza
            A_c_eff_x = 1000.0 * h_c_eff   # mm² per striscia 1 m, dir. x
            A_c_eff_y = 1000.0 * h_c_eff   # mm² per striscia 1 m, dir. y

            rho_eff_x = (arm.Asx_inf / A_c_eff_x) if A_c_eff_x > 0 else 0.01
            rho_eff_y = (arm.Asy_inf / A_c_eff_y) if A_c_eff_y > 0 else 0.01

            # Per la verifica si usa la direzione più sfavorevole (rho_eff minore → fessure più ampie)
            rho_eff   = min(rho_eff_x, rho_eff_y)
            A_s_eff   = min(arm.Asx_inf, arm.Asy_inf)   # corrispondente alla dir. critica

            print(f"    Armatura biassiale:")
            print(f"      Asx_inf={arm.Asx_inf:.1f}  ρeff_x={rho_eff_x:.4f}")
            print(f"      Asy_inf={arm.Asy_inf:.1f}  ρeff_y={rho_eff_y:.4f}  → dir. critica ρeff={rho_eff:.4f}")

        else:
            # Trave / Pilastro: armatura in mm² su larghezza b
            A_s_eff = arm.A_s_trazione if arm.A_s_trazione > 0 else 1.0   # evita /0
            A_c_eff = min(b, 1000) * h_c_eff
            rho_eff = A_s_eff / A_c_eff if A_c_eff > 0 else 0.01

        # ------------------------------------------------------------------
        # TENSIONE NELL'ACCIAIO
        # ------------------------------------------------------------------
        if sigma_s_MPa is not None:
            sigma_s = sigma_s_MPa
        else:
            M_Nmm = abs(elemento.sollecitazioni[2]) * 1e6
            z = 0.9 * d
            sigma_s = M_Nmm / (A_s_eff * z) if (A_s_eff * z) > 0 else 0.0

        k_t = 0.4   # carico di lunga durata
        eps_sm = (sigma_s / E_s
                  - k_t * elemento.cls.f_ctm() / (rho_eff * E_s)
                  if rho_eff > 0 else 0.0)
        eps_cm = k_t * elemento.cls.f_ctm() / E_c
        eps_sm_cm = max(eps_sm - eps_cm, 0.6 * sigma_s / E_s)

        phi_eq = phi_b   # per barre di uguale diametro

        k1 = 0.8
        k2 = 0.5
        k3 = 3.4
        k4 = 0.425
        s_r_max = k3 * c + k1 * k2 * k4 * phi_eq / rho_eff

        w_k = s_r_max * eps_sm_cm

        verificato = w_k <= w_lim
        stato = "[OK]" if verificato else "[X] "
        print(f"    σs={sigma_s:.1f} MPa  ρeff={rho_eff:.4f}  sr,max={s_r_max:.1f} mm")
        print(f"    εsm-εcm={eps_sm_cm:.2e}")
        print(f"    {stato} wk={w_k:.3f} mm  {'≤' if verificato else '>'} wlim={w_lim:.2f} mm")

        res = {
            "w_k": w_k, "w_lim": w_lim,
            "s_r_max": s_r_max, "eps_sm_cm": eps_sm_cm,
            "sigma_s": sigma_s, "rho_eff": rho_eff,
            "verificato": verificato,
        }
        elemento.risultati["fessurazione"] = res
        return res

    # ------------------------------------------------------------------
    # VERIFICA DOMINIO M-N (pressoflessione — wrapper DominioMMN)
    # ------------------------------------------------------------------
    def dominio_mmn(self, elemento: ElementoStrutturale,
                    My_kNm: float = 0.0) -> dict:
        """
        Verifica a pressoflessione deviata tramite il motore a fibre di DominioMMN.

        Legge:  N, M da elemento.sollecitazioni; My_kNm parametro opzionale
        Scrive: elemento.risultati['mmn']
        """
        from DominioMMN import verifica_sezione_mmn

        elemento.intestazione()
        print("  ▶ VERIFICA DOMINIO M-N")

        N_N    = elemento.sollecitazioni[0] * 1000       # kN → N
        Mx_Nmm = elemento.sollecitazioni[2] * 1e6        # kNm → N·mm
        My_Nmm = My_kNm * 1e6

        delta = verifica_sezione_mmn(
            b=elemento.b, h=elemento.h,
            N_sd=N_N, Mx_sd=Mx_Nmm, My_sd=My_Nmm
        )

        res = {
            "delta_min_Nmm": delta,
            "delta_min_kNm": delta / 1e6,
            "verificato": delta >= 0,
        }
        elemento.risultati["mmn"] = res
        return res