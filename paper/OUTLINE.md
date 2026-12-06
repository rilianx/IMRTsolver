# Estructura del paper (nueva versión del Global Score)

**Borrador en LaTeX: `paper/main.tex` (+ `refs.bib`, `figs/`, `tables/`; `latexmk -pdf main.tex`).** Método final v3:
FMO con VT (λ=3e-5) sobre 10% de vóxeles, redondeo (regresión unimodal, k-means a 5 niveles, escalado, LP de niveles) y
GS ILS (50k evaluaciones). Resultados en `experiments/RESULTS.md` (sección "Método final v3").

Borrador de estructura. Cada tabla y figura indica el script que la genera y los datos (`experiments/results/`, no
versionados; se regeneran con los `run_*.sh`). Detalle de cada experimento en `experiments/RESULTS.md`.

## Mensaje central

Un objetivo clínicamente interpretable (Global Score: criterios dosis-volumen normalizados, con la admisibilidad
del tumor como restricción y criterios que solo cuentan para planes admisibles) guía una búsqueda local de
intensidades entregables (≤ 5 niveles por estación, filas unimodales) desde una FMO convexa del mismo objetivo.
Frente al optimizador previo (z, ajustado con irace) baja la dosis en órganos de riesgo con cobertura y
homogeneidad del PTV dentro de los límites clínicos (RTOG 0415, ICRU 83).

## 1. Introduction
- IMRT, FMO/DAO, modelo basado en intensidades (IBO); problema de objetivos ponderados poco interpretables.
- Contribuciones: (i) GS con criterios dosis-volumen, dosis alta en recto y puntos calientes del PTV, con términos
  condicionados a la admisibilidad; (ii) ILS con guía por gradiente, movimiento de intercambio y rescate;
  (iii) FMO convexa del mismo GS + redondeo entregable como punto de partida; (iv) evaluación clínica (DVH,
  indicadores) en CERR y TRT, ablación y cota inferior.

## 2. Related work
- Fuente: informe de estado del arte (`Estado del arte IMRT y Global Score.md`, scratchpad de la sesión; pasarlo a `paper/`).
- FMO convexa con CVaR (Romeijn 2006), DAO/generación de columnas, metaheurísticas para IBO (trabajo previo del grupo),
  scores clínicos / planificación basada en conocimiento.

## 3. Problem and Global Score
- Modelo IBO: intensidades enteras 0-28, ≤ 5 niveles por estación, filas unimodales.
- GS: criterios D, Dmean, Dlow, Dhigh; `!` duros, `@` solo si admisible; GS_RELU.
- Tabla 1: criterios y pesos del GS final (`eval_functions/hd/gs_oar_ptv_0.5.txt`).

## 4. Method
- 4.1 ILS (vecindarios aperture/intensity/swap, guía por gradiente, filtro de admisibilidad, rescate v2).
- 4.2 FMO convexa (LP, HiGHS; cobertura como CVaR inferior) y redondeo entregable (regresión unimodal, k-means a
  5 niveles, escalamiento mínimo). `fmo_baseline.py`.
- 4.3 Cota inferior (relajación LP). `lower_bound.py`.

## 5. Experimental setup
- Instancias: CERR próstata (14 conjuntos equidistantes), TRT (5 pacientes × 14; banco 20 para calibrar, prueba 50;
  TRT004 aparte).
- Calibración: irace (z y GS), pesos de HD y PTV en el banco. Presupuesto 10 000 evaluaciones, 3 semillas.
- Métricas: GS, admisibilidad, indicadores (D95, HI, V107, Dmean y Vx de recto y vejiga), Wilcoxon pareado.

## 6. Results
| # | Contenido | Script | Datos |
|---|---|---|---|
| Tabla 2 | GS final: z, ILS uniforme, FMO continua, FMO redondeada, método v3 (CERR, TRT) | `paper_table_methods.py` | `curvef_z_*`, `curvef_uni_*`, `fmo_ptv_cpu`, `fmo_v3`, `v3_full_*` |
| Tabla 3 | Indicadores clínicos v3 vs z | `indicators.py --csv`, `paper_indicators_tex.py` | `v3_fm_*`, `fm_f_*` (`run_v3_fm.sh`) |
| Fig. 1 | DVH medios v3 vs z (CERR, TRT) | `indicators.py --png` (PLOT_LANG=en) | `v3_fm_*`, `fm_f_*` |
| Fig. 2 | Curvas calidad-tiempo (CERR; TRT por paciente) | `plot_curve.py`, `plot_curve_groups.py` (PLOT_LANG=en) | `curvef_z_*`, `curvel_uni_*`, `curvef_fmo_*`, `v3_full_*` |
| Tabla 4 | Ablación v3 (VT, LP de niveles, inicio FMO, ILS, `@`, swap, gradiente) | `ablation_v3.py` | `run_final_v3.sh` |
| Tabla 5 | Calibración de los pesos HD y PTV (banco) | `indicator_table.py` | `run_hd_sweep.sh`, `run_ptv_sweep.sh` |
| Tabla 6 | Cota inferior vs mejor solución | `lower_bound.py` | prototipo CERR |
| Tabla 7 | Comparación con el paper anterior (GS2, z) | `ablation_table.py` | CERR |

## 7. Discussion
- Brecha continuo-entregable (−0.12 vs −0.09): la discretización (≤ 5 niveles, filas unimodales) domina; escapes
  locales y multiarranque no la cierran (rama `ils-escape`). Trabajo futuro: DAO por generación de columnas,
  optimización de ángulos (rama `gscore-bao`).
- D95 justo en 72.2 Gy (el GS no premia sobrecobertura); TRT004 (instancia difícil: z no admisible en 20/100).
- Limitaciones: vóxeles de órganos que varían entre conjuntos de ángulos en TRT; tiempos (FMO 3-5 min).

## 8. Conclusions

## Pendientes
- Verificar las referencias marcadas VERIFY en `refs.bib` y la tabla de diferenciación con los trabajos del grupo.
- Autores y afiliaciones; revista destino.
- TRT004; segmentos/MU; caso público CORT.
- Revisar la no monotonía del peso 1.0 del PTV.
- Estado de TETCI-2026-0711 (confirmar con Guillermo) y decisión sobre TRT004.
