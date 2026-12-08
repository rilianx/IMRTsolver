# Resultados de las mejoras del ILS (dic. 2026)

Configuración base (la del paper): `--maxeval=10000 --min-delta=1e-4 --perturbation-size=3 --pr-neigh=0.2,1.0
--evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --sf=0 --of=1`. Valor reportado: `gs_oar` (GS_RELU) del
mejor plan, menor es mejor. Comparación pareada por instancia (mediana sobre semillas), test de Wilcoxon.
Campañas: `python3 experiments/campaign.py run|compare ...` (resultados crudos en `experiments/results/`, no versionados).

## Entrenamiento: 20 instancias TRT (`bank_trt20.txt`), semillas 1-2

| campaña | gs_oar | mejores/peores vs base | p | no admisibles | tiempo (s) |
|---|---|---|---|---|---|
| base (semillas 1-2) | -0.0735 | | | 0/40 | 4.0 |
| base (semillas 3-4): ruido | -0.0738 | 10/10 | 0.87 | 0/40 | 4.0 |
| GS2 + 1e-6·F (`--sf-mix`) | -0.0727 | 9/11 | 0.33 | 0/40 | 4.5 |
| GS2 + 1e-5·F | -0.0476 | 9/11 | 0.65 | 1/40 | 4.6 |
| GS2 + 1e-4·F | +0.1500 | 5/15 | 0.04 | — | 4.1 |
| Dlow95 ≥ 72.2 en la función de búsqueda | -0.0639 | 1/19 | 4e-6 | 0/40 | 4.2 |
| Dlow95 ≥ 71 | -0.0680 | 5/15 | 6e-4 | 0/40 | 4.0 |
| ε = 1e-5 | -0.0764 | 14/6 | 0.015 | 0/40 | 3.6 |
| ε = 1e-6 | -0.0476 | 14/6 | 0.12 | 1/40 | 4.0 |
| `--targeted` siempre, ε = 1e-4 | +0.1005 | 14/6 | 0.57 | 6/40 | 4.5 |
| `--targeted` solo con plan admisible, ε = 1e-5 | -0.0780 | 17/3 (15/5 vs ε=1e-5) | 6e-4 (0.006) | 0/40 | 4.2 |
| ídem + tabú de 20 movimientos | -0.0783 | 18/2 | 1e-5 | 0/40 | 4.8 |

Movimientos evaluados (TRT002_07 / TRT004_00, base): ningún delta es 0 (no hay mesetas); 80-95% empeoran,
2-11% mejoran menos que ε, 3-9% se aceptan.

Dmax del PTV como restricción dura (`!D 00`): no reduce las violaciones (8/40 → 9/40, todas en TRT004) y empeora el GS.
TRT004 tiene Dmax/D95 = 1.38 con fluencia uniforme (1.08-1.13 en los demás pacientes y en CERR); cumplir
Dmax ≤ 81.32 con D95 ≥ 72.2 exige ≤ 1.126 y tampoco lo logra la búsqueda guiada por F (D95 65.2, Dmax 85.5).

## Prueba: 14 instancias CERR (`cerr14.txt`), semillas 1-10

| campaña | gs_oar | mejores/peores | p | tiempo (s) |
|---|---|---|---|---|
| base | -0.0710 | | | 5.3 |
| ε = 1e-5 | -0.0716 | 7/7 vs base | 0.39 | 4.6 |
| ε = 1e-5 + `--targeted` | -0.0730 | 10/4 vs base | 0.02 | 5.9 |
| base con 11200 evaluaciones (igual tiempo) | -0.0720 | | | 5.8 |
| ε = 1e-5 + `--targeted` vs base a igual tiempo | | 9/5 | 0.5 | |
| ε = 1e-5 + `--targeted`, gradiente solo con plan admisible (commit posterior) | -0.0730 | 10/4 vs base | 0.02 | 4.6 |

El gradiente se calculaba en cada iteración pero solo se usa con el plan admisible (7-26% de las llamadas); calcularlo
solo entonces da los mismos resultados en menos tiempo (4.6 s frente a 5.3 s de la base): la variante es mejor que la
base usando menos tiempo.

Presupuesto (3 instancias CERR × 3 semillas, base): 10k → -0.067, 20k → -0.072, 30k → -0.074, 50k → -0.076 (27 s).

## Movimientos compuestos (varios beamlets a la vez), descartados

Vecindario `compound` (k = 16, 8, 4, 2 beamlets de una estación con la mejor mejora predicha por el gradiente, aplicados
como secuencia de movimientos de beamlet válidos y evaluados una vez), solo con plan admisible. Banco TRT, ε = 1e-5,
`--targeted`: -0.0779 frente a -0.0780 sin el vecindario (8/12, p = 0.73), +10% de tiempo; 203 compuestos aceptados
frente a 39 295 movimientos de beamlet.

Diagnóstico (TRT002_07, TRT001_03): el plan queda en el borde D95 = 72.2. Con el gradiente usado por `--targeted`
(que incluye el término del tumor) los compuestos rompen la admisibilidad (delta real medio +0.4 a +0.75, predicho
-0.001 a -0.003). Si se excluyen los beamlets que reducen la dosis de los vóxeles fríos, todos empeoran levemente
(+0.0002 a +0.004); con el gradiente correcto de GS2 admisible (sin término del tumor) no queda ningún candidato:
casi todo beamlet que se puede reducir toca un vóxel frío. Mejorar exige intercambios (bajar donde se alivian los órganos
y subir donde se compensan los vóxeles fríos), que el ILS hace con muchos pasos pequeños alternados.

## Movimiento de intercambio (`swap`)

Con plan admisible, por estación: candidatos A a bajar (mayor alivio de órganos por dosis quitada a los vóxeles fríos) y
B a subir (mayor dosis a los vóxeles fríos por dosis agregada a los órganos); se evalúan los pares con cambio predicho
de los vóxeles fríos ≥ 0 y de los órganos < 0, ordenados por la mejora predicha. Configuración: ε = 1e-5, `--targeted`,
`--neighborhoods=swap,aperture,intensity --pr-neigh=1.0,0.2,1.0`.

Banco TRT (20 instancias × 2 semillas), contra `--targeted` sin intercambio (-0.0780, 3.8 s):

| candidatos por estación | gs_oar | mejores/peores | p | tiempo (s) |
|---|---|---|---|---|
| 3 | -0.0815 | 18/2 | 1e-5 | 4.5 |
| 6 | -0.0817 | 19/1 | 4e-6 | 4.2 |
| 12 | -0.0810 | 18/2 | 3e-5 | 4.1 |
| 6, vóxeles fríos = 7% más frío | -0.0807 | 7/13 vs 6 | 0.017 | 4.1 |
| 6, vóxeles fríos = 10% más frío | -0.0815 | 10/10 vs 6 | 0.57 | 4.2 |

Se aceptan 2-5% de los intercambios evaluados; la mayoría de los rechazados rompe la admisibilidad (el D95 depende
de los vóxeles en el percentil, que la aproximación lineal no captura).

CERR (14 instancias × 10 semillas):

| campaña | gs_oar | GS lineal | D95 | Dmax | Dmean vejiga | Dmean recto | mejores/peores vs base | tiempo (s) |
|---|---|---|---|---|---|---|---|---|
| base (paper) | -0.0710 | 0.9289 | 72.21 | 79.62 | 32.60 | 41.08 | | 5.3 |
| base, 11200 evaluaciones | -0.0720 | | | | | | 14/0 | 5.8 |
| ε=1e-5 + `--targeted` | -0.0730 | 0.9269 | 72.21 | 79.04 | 33.13 | 40.45 | 10/4 | 4.6 |
| ε=1e-5 + `--targeted` + `swap` | -0.0765 | 0.9234 | 72.21 | 78.78 | 33.02 | 39.49 | 14/0 (p=1e-4) | 4.5 |

El intercambio también es mejor que `--targeted` solo en las 14 instancias (p = 1e-4). Su calidad es comparable a la
de la base con 50 000 evaluaciones (-0.076 en 3 instancias, 27 s).

## Filtro exacto de admisibilidad en los intercambios

La dosis es lineal en las intensidades: el número de vóxeles del PTV bajo 72.2 Gy después de un intercambio se calcula
exactamente recorriendo las columnas de A y B, y los pares que romperían la admisibilidad se descartan sin evaluarlos
(ahora es el comportamiento del vecindario `swap`; las campañas `swap3/6/12` de arriba usaban el filtro aproximado).

Diagnóstico (semilla 1): intercambios que rompen la admisibilidad 4807 → 12 (TRT002_07), 1604 → 1 (TRT001_03),
1523 → 37 (TRT004_00); aceptación 2-5% → 10-23%.

Banco TRT: -0.0835 frente a -0.0817 con el filtro aproximado (17/3, p = 0.002); con 12 candidatos -0.0844 (16/4 vs 6,
p = 0.012) pero más lento: a igual tiempo 6 y 12 candidatos son equivalentes (curva abajo), se deja 6.

## Curva calidad-tiempo (CERR, 14 instancias × 5 semillas, 50 000 evaluaciones)

`python3 experiments/curve.py curve_base curve_swap6x curve_swap12x`; figura `experiments/curve_cerr.png`, datos
`experiments/curve_cerr.csv`. Mejor gs_oar alcanzado hasta cada tiempo de CPU de la búsqueda (promedio por instancia y
luego entre instancias; "-" mientras alguna corrida no es admisible):

| tiempo (s) | base (paper) | swap, 6 cand. | swap, 12 cand. |
|---|---|---|---|
| 3 | -0.0650 | - | - |
| 4 | -0.0689 | -0.0751 | -0.0754 |
| 5 | -0.0708 | -0.0772 | -0.0773 |
| 8 | -0.0741 | -0.0799 | -0.0798 |
| 10 | -0.0754 | -0.0811 | -0.0806 |
| 15 | -0.0772 | -0.0828 | -0.0826 |
| 20 | -0.0782 | -0.0836 | -0.0838 |
| 30 | -0.0794 | -0.0850 | -0.0853 |

Base vs swap (6 candidatos) a igual tiempo: mejor en 14/14 instancias a 5, 10 y 30 s (Wilcoxon p = 1.2e-4 en cada
caso). El swap alcanza a los 7.5 s la calidad que la base logra a los 30 s.

## Ajuste con irace y prueba: GS contra z(x) como función de búsqueda

Ajuste (`experiments/irace/`): mismo presupuesto (1500 corridas, firstTest 20) en las 20 instancias TRT de entrenamiento,
minimizando gs_oar del mejor plan, 10 000 evaluaciones por corrida.
- z (F): mejor configuración w_PTV = 8.09, Zmax vejiga/recto = 65.7/62.7, Zmin/Zmax PTV = 76.9/77.4, ε = 1e-5, pr = 0.28,
  perturbación 3 (gs_oar medio en entrenamiento 0.133: quedan planes no admisibles). La élite alternativa (w_PTV 9.1,
  Zmax órganos ~54, PTV 78.7/81.5) es equivalente: el paisaje es plano.
- GS (GS2 + `--targeted` + `swap`): ε = 1e-5, pr = 0.23, perturbación 4, 11 candidatos (casi igual a la configuración
  elegida a mano: -0.0855 frente a -0.0847 en las mismas 27 instancias).

Prueba (`experiments/run_test_tuned.sh`; instancias no usadas en el ajuste):

| conjunto | guía | gs_oar (media / mediana) | mejores/peores | no admisibles | Dmean vejiga / recto (admisibles) | D95 / Dmax (admisibles) |
|---|---|---|---|---|---|---|
| CERR (14 × 10 semillas) | z | -0.0144 / -0.0143 | | 0/140 | 44.67 / 51.87 | 73.70 / 79.44 |
| | GS | -0.0526 / -0.0785 | 14/0 (p = 1.2e-4) | 3/140 | 32.49 / 39.21 | 72.21 / 78.80 |
| TRT prueba (50 × 5 semillas) | z | 0.1657 / 0.1658 | | 52/250 (TRT004 50, TRT001 2) | 37.63 / 41.13 | 72.93 / 80.59 |
| | GS | -0.0745 / -0.0836 | 50/0 (p = 1.8e-15) | 2/250 | 29.93 / 35.63 | 72.21 / 82.03 |

### Planes no admisibles con GS (5/390)

El plan inicial (intensidad uniforme 5) tiene D95 ≈ 32 Gy; el D95 sube ~1 Gy cada ~400 evaluaciones con movimientos de
beamlet hasta que un movimiento de nivel lo lleva a 72.2. Algunas semillas no llegan antes del fin del presupuesto
(p. ej. equidist00-s4: D95 = 53.9 a las 10 000 evaluaciones). Alternativas probadas (banco TRT, contra -0.0850):
- `gs_oar` como función de búsqueda (solo cambia la fase no admisible): arregla los 3 fallos de CERR, pero -0.0789
  en el banco (0/20, p = 2e-6).
- `--rescue` (si una búsqueda local termina no admisible, continúa con gs_oar): arregla 1 de los 3 fallos (el que se
  estanca cerca del umbral), sin cambiar las corridas que no fallan.
- `--initial-intensity` uniforme 8, 10 o `auto` (la menor que cumple D95 ≥ 72.2 por linealidad de la dosis): -0.0817,
  -0.0569 (1 no admisible), -0.0819 en el banco (2/18, 7/13, 4/16): partir de un nivel alto deja una estructura de
  aperturas peor.

### Acelerar el ascenso a la admisibilidad

Con la configuración ajustada, alcanzar la primera solución admisible toma (mediana) 6537 evaluaciones en CERR y 4364
en el banco TRT: el D95 sube desde ~32 Gy con movimientos de beamlet (0.56 ms/evaluación) hasta que un movimiento de
nivel lo lleva a 72.2.

- `--climb-levels`: mientras el plan no es admisible, se explora primero el vecindario de niveles (GS2 sigue decidiendo).
  Admisible en ~80-90 evaluaciones (mediana 79 en el banco). Calidad igual a igual número de evaluaciones (-0.0841 vs
  -0.0850, 9/11, p = 0.43) pero peor a igual tiempo (a 5.7 s: 4/20, p = 0.003): el ascenso por niveles cuesta 3.8 ms por
  evaluación y la fase admisible ~1 ms; el ascenso lento es barato y construye la estructura de niveles.
- `--climb-after=0.5`: el ascenso por niveles solo si a la mitad del presupuesto el plan no es admisible (rescate).
- Filtro de admisibilidad de los intercambios perezoso (solo al evaluar cada par): resultados idénticos, menos tiempo.
- Intercambio como último vecindario (`--neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0`): banco -0.0849
  vs -0.0850 (8/12, p = 0.55) en 4.8 s vs 5.7 s.

CERR (14 × 10 semillas; variantes comparadas en el conjunto de prueba porque el banco no tuvo fallos):

| configuración | no admisibles | gs_oar mediana | mejores/peores vs ajustada | p | tiempo (s) |
|---|---|---|---|---|---|
| ajustada (swap primero) | 3/140 | -0.0785 | | | 4.9 |
| + `--climb-after=0.5` | 0/140 | -0.0777 | 4/10 | 0.10 | 6.6 |
| swap último | 3/140 | -0.0781 | 4/10 | 0.15 | 4.7 |
| swap último + `--climb-after=0.5` | 0/140 | -0.0770 | 3/11 | 0.011 | 5.1 |

Confirmación en las 50 TRT de prueba (5 semillas), no usadas para elegir estas variantes:

| configuración | no admisibles | gs_oar mediana | Dmean vejiga / recto (admisibles) | mejores/peores | tiempo (s) |
|---|---|---|---|---|---|
| z (irace) | 52/250 | 0.1658 | 37.63 / 41.13 | | 2.5 |
| GS ajustada (swap primero) | 2/250 | -0.0836 | 29.93 / 35.63 | | 5.1 |
| GS final (swap último + `--climb-after=0.5`) | 0/250 | -0.0818 | 30.21 / 35.90 | 9/41 vs ajustada (p = 2e-6); 50/0 vs z (p = 1.8e-15) | 5.3 |

La configuración final elimina los planes no admisibles con un costo de ~2% en gs_oar (~0.3 Gy por órgano): el rescate se
activa también en corridas que habrían alcanzado la admisibilidad después de la mitad del presupuesto.

## Indicadores clínicos y DVH: GS final vs z (irace)

`experiments/run_final_fm.sh` (CERR semillas 1-3, TRT prueba semillas 1-2, guardando la dosis del mejor plan) y
`experiments/indicators.py` (mediana por instancia; Wilcoxon pareado; "mejores/peores" = instancias donde GS es mejor/peor).
Tablas completas: `indicators_cerr.csv`, `indicators_trt.csv`; DVH promedio con banda 10-90: `dvh_cerr.png`, `dvh_trt.png`.

CERR (14 instancias):

| indicador | z | GS | GS mejor/peor | p |
|---|---|---|---|---|
| PTV D98 | 72.8 | 69.8 | 0/14 | 1e-4 |
| PTV HI | 0.072 | 0.107 | 0/14 | 1e-4 |
| PTV V95% | 98.9 | 95.0 | 0/14 | 1e-4 |
| Recto Dmean | 51.8 | 39.4 | 14/0 | 1e-4 |
| Recto V50 | 66.7 | 38.4 | 14/0 | 1e-4 |
| Recto V75 | 13.3 | 13.0 | 8/6 | 0.43 |
| Vejiga Dmean | 44.6 | 32.7 | 14/0 | 1e-4 |
| Vejiga V80 | 0.00 | 0.41 | 1/11 | 0.003 |

TRT prueba (50 instancias, incluye TRT004 donde z no es admisible):

| indicador | z | GS | GS mejor/peor | p |
|---|---|---|---|---|
| PTV HI | 0.142 | 0.161 | 5/45 | 1e-12 |
| PTV V107% | 2.7 | 12.2 | 12/11 | 0.07 |
| Recto Dmean | 38.8 | 35.9 | 49/1 | 2e-14 |
| Recto V50 | 45.6 | 38.0 | 50/0 | 2e-15 |
| Recto V70 | 16.0 | 17.3 | 18/32 | 0.003 |
| Recto V75 | 7.0 | 9.9 | 9/41 | 1e-8 |
| Vejiga Dmean | 32.4 | 30.2 | 40/10 | 8e-8 |

Sin TRT004 (40 instancias con ambos admisibles en las 5 TRT): recto V70 18.9 vs 16.9% (GS 10/30), V75 10.3 vs 7.0% (6/34),
PTV V107% 0.21 vs 0.02%, HI 0.13 vs 0.11. En TRT004 GS es admisible (D95 72.21) pero con V107% = 59.9% (puntos calientes);
z no es admisible (D95 65.99).

Lectura: GS baja fuertemente las dosis medias e intermedias de los órganos (lo que mide su criterio Dmean), a costa de la
homogeneidad del PTV (queda justo en D95 = 72.2) y de un poco más de volumen de recto a dosis altas (V70-V75) en TRT.
El GS actual no penaliza las dosis altas de los órganos; un criterio de alta dosis (p. ej. recto D2/V70) es la extensión natural.

## Criterio de dosis alta en recto (GS+HD)

Nuevo tipo de criterio `Dhigh x` (media del x% más caliente; versión suave de D x para cotas superiores) y prefijo `@`
(el criterio cuenta solo cuando el plan es admisible, también en la función de búsqueda GS2). Límite RTOG 0415
V75 < 15% del recto ⇔ D15 ≤ 75 Gy. Barrido en el banco de entrenamiento (`run_hd_sweep.sh`, 20 TRT × 2
semillas, `indicator_table.py`; sin TRT004):

| variante | no adm. | HI | V107 | R Dmean | R V70 | R V75 | B Dmean | B V80 |
|---|---|---|---|---|---|---|---|---|
| z | 0/32 | 0.114 | 0.02 | 41.06 | 16.57 | 6.71 | 37.79 | 0.10 |
| GS | 0/32 | 0.124 | 0.00 | 38.54 | 19.19 | 9.84 | 34.81 | 0.10 |
| Dhigh 0.125 (sin `@`, 40 corridas) | 17/40 | | | | | | | |
| Dhigh 0.125 + `--rescue` (40 corridas) | 5/40 | | | | | | | |
| `@Dhigh` 0.125 | 0/32 | 0.123 | 0.02 | 38.32 | 18.44 | 8.33 | 34.86 | 0.25 |
| `@Dhigh` 0.25 | 0/32 | 0.123 | 0.15 | 38.46 | 18.30 | 7.61 | 35.01 | 0.29 |
| **`@Dhigh` 0.5** | 0/32 | 0.128 | 0.61 | 38.14 | 17.69 | 6.78 | 35.20 | 0.74 |
| `@Dhigh` 1.0 | 0/32 | 0.129 | 2.28 | 38.23 | 16.79 | 5.93 | 35.52 | 0.83 |
| RTOG (recto V75, V70; vejiga V80), total 1.0 | 0/32 | 0.128 | 3.66 | 38.11 | 17.15 | 6.60 | 35.37 | 0.51 |

Sin `@` el término de dosis alta compite con la cobertura del tumor en la zona de solapamiento y la búsqueda se estanca bajo
D95 = 72.2. Elegida: `@Dhigh 15 1 0 75 0.5` (`eval_functions/hd/gs_*_rDhighA15_0.5.txt`): V75 al nivel de z con
el menor costo en puntos calientes del PTV.

Validación en conjuntos de prueba (`run_final_fm.sh`; `indicators_hd_*.csv`, `dvh_hd_*.png`):

| | z | GS | GS+HD | GS+HD vs z (mejor/peor, p) |
|---|---|---|---|---|
| CERR recto V75 | 13.3 | 13.0 | 7.9 | 14/0, 1e-4 |
| CERR recto Dmean | 51.8 | 39.4 | 40.0 | 14/0, 1e-4 |
| CERR vejiga Dmean | 44.6 | 32.7 | 33.7 | 14/0, 1e-4 |
| CERR PTV HI | 0.072 | 0.107 | 0.092 | 1/13, 2e-4 |
| TRT* recto V75 | 6.98 | 10.27 | 6.98 | 22/18, 0.75 |
| TRT* recto V70 | 16.85 | 18.89 | 17.50 | 21/19, 0.28 |
| TRT* recto Dmean | 41.16 | 38.47 | 38.55 | 39/1, 9e-12 |
| TRT* vejiga Dmean | 37.80 | 34.87 | 35.45 | 39/1, 4e-12 |
| TRT* vejiga V80 | 0.18 | 0.14 | 0.72 | 11/17, 0.01 |
| TRT* PTV V107 | 0.02 | 0.21 | 0.83 | 8/12, 0.015 |
| tiempo TRT (s) | 2.5 | 5.1 | 6.9 | |

TRT* = 40 instancias de prueba sin TRT004. GS+HD: 0 planes no admisibles (CERR 0/42, TRT 0/100). La desventaja de GS en
dosis alta del recto desaparece (V70/V75 sin diferencia significativa con z en TRT, mejor en CERR) y se mantienen las ventajas
en dosis medias (~2.5 Gy en TRT, ~11 Gy en CERR). Costos: algo más de vejiga V80 y de V107 del PTV (< 1%), y ~35% más de tiempo
(el percentil del recto se recalcula en cada evaluación).

## Curva calidad-tiempo en TRT prueba: GS+HD vs z

`run_curve_trt.sh` (50 TRT de prueba × 3 semillas, 50 000 evaluaciones; ambas campañas registran el objetivo GS+HD,
columna 8), `python3 experiments/curve.py curve_trt_f curve_trt_gshd --col 8 --gs --exclude TRT004`; figura
`curve_trt.png`, datos `curve_trt.csv`. Sin TRT004 (z nunca es admisible ahí). "-" mientras alguna corrida no es admisible.

| tiempo (s) | z (irace) | GS+HD |
|---|---|---|
| 3 | -0.0589 | - |
| 5 | -0.0609 | -0.0782 |
| 10 | -0.0629 | -0.0842 |
| 20 | -0.0640 | -0.0880 |
| 30 | -0.0640 | -0.0890 |
| 60 | -0.0640 | -0.0901 |

A igual tiempo GS+HD es mejor en 36/40 instancias a 5 s (p = 1e-9), 39/40 a 10 s y 40/40 a 30 s (p = 2e-12). Primer plan
admisible: mediana 1.3 s (z) y 2.2 s (GS+HD), máximo 2.8 y 4.4 s. z agota sus 50 000 evaluaciones en ~12-20 s y queda
estancada en su propio óptimo local de F. Parte de la campaña GS+HD corrió con un proceso extra (HiGHS) compitiendo por las 4 CPU,
así que sus tiempos son algo pesimistas.

## Cota inferior (prototipo, CERR equidist00)

`experiments/lower_bound.py`: relajación continua del modelo (0 ≤ x ≤ 28, sin niveles ni aperturas, todos los vóxeles),
objetivo GS+HD exacto (Dmax y Dhigh como LP), HiGHS 1.16, 1 hilo, con otros procesos compitiendo por la CPU.

| | GS+HD | tiempo |
|---|---|---|
| plan de la heurística (IBO, entregable) | -0.0719 | 8 s |
| mejor fluencia continua encontrada (LP con el conjunto de vóxeles cubiertos del plan heurístico, D95 exacto) | -0.119 | 55 s |
| MILP (binaria por vóxel del PTV): mejor solución factible | -0.109 | 15 min (límite) |
| MILP: cota dual | -0.2457 | 15 min (límite) |
| cota LP (D95 relajado como Σ min(d, 72.2) ≥ m·72.2) | -0.2490 | 3 min |

La cota LP es válida pero débil: su solución tiene D95 real = 52 Gy (58% del PTV ≥ 72.2). El MILP big-M apenas la mejora en
15 min (formulación débil, ~15 000 binarias). El óptimo de la fluencia continua está en [-0.246, -0.119]; la distancia entre el
plan entregable y la mejor fluencia continua conocida (0.047) es una cota superior del costo de la entregabilidad + heurística.

## Corrección del rescate (v2)

En la ablación (v1) quitar el rescate mejoraba TRT (37/13). Causa: el ascenso por niveles se activaba cada vez que el plan
actual no era admisible, lo que ocurre a menudo tras perturbar el mejor plan, aunque ya se hubiera encontrado uno admisible.
v2: el ascenso solo actúa antes del primer plan admisible (`ILS::ever_admissible`). 10 000 evaluaciones, 3 semillas:

| | CERR no adm. | CERR GS+HD media | TRT no adm. | TRT GS+HD media |
|---|---|---|---|---|
| v2 | 0/42 | -0.0756 | 0/150 | -0.0904 |
| v1 | 0/42 | -0.0724 (v2 mejor 12/14, p = 6e-4) | 0/150 | -0.0882 (v2 mejor 38/50, p = 3e-4) |
| sin rescate | 2/42 | -0.0175 (v2 mejor 10/14, p = 0.049) | 0/150 | -0.0906 (14/15, p = 0.71) |

Se re-ejecutan con v2 la ablación, `run_final_fm.sh` (GS+HD) y la curva TRT; las secciones anteriores con GS+HD son de v1.

## Resultados finales con v2 (GS+HD, rescate corregido)

### Ablación (`run_ablation.sh`, `ablation_table.py`; GS+HD recalculado desde la dosis final; 3 semillas, 10 000 evaluaciones)

| variante | CERR no adm. | CERR GS+HD | CERR mejor/peor vs completo | TRT no adm. | TRT GS+HD | TRT mejor/peor | tiempo TRT (s) |
|---|---|---|---|---|---|---|---|
| GS+HD completo | 0/42 | -0.0756 | | 0/150 | -0.0904 | | 8.1 |
| sin `@` | 42/42 | 1.161 | 0/14 | 150/150 | 1.158 | 0/50 | 7.1 |
| sin swap | 0/42 | -0.0654 | 0/14 | 0/150 | -0.0754 | 0/50 | 5.4 |
| sin rescate | 2/42 | -0.0175 | 4/10 (p = 0.049) | 0/150 | -0.0906 | 14/15 (p = 0.71) | 7.7 |
| sin guía por gradiente (ni swap ni rescate) | 2/42 | -0.0018 | 0/14 | 0/150 | -0.0666 | 0/50 | 4.9 |
| sin dosis alta (GS) | 0/42 | -0.0692 | 0/14 | 0/150 | -0.0801 | 1/49 | 6.4 |
| z (irace) | 0/42 | -0.0053 | 0/14 | 20/100 | 0.1626 | 1/49 | 2.5 |

A igual tiempo (GS+HD completo cortado en el tiempo de cada corrida de la variante, TRT sin TRT004, v1): mejor que sin swap
40/40 y que sin guía 39/40.

### Indicadores clínicos v2 (`indicators_hd_*.csv`, `dvh_hd_*.png`)

| | z | GS+HD v2 | GS+HD vs z (mejor/peor, p) |
|---|---|---|---|
| TRT* recto Dmean | 41.16 | 38.40 | 40/0, 2e-12 |
| TRT* vejiga Dmean | 37.80 | 35.12 | 40/0, 2e-12 |
| TRT* recto V70 | 16.85 | 17.43 | 22/18, 0.39 |
| TRT* recto V75 | 6.98 | 6.74 | 24/16, 0.47 |
| TRT* vejiga V80 | 0.18 | 0.18 | 17/11, 0.20 |
| TRT* PTV V107 | 0.02 | 0.03 | 12/3, 0.06 |
| TRT* PTV HI | 0.11 | 0.12 | 10/30, 5e-6 |
| CERR recto Dmean | 51.82 | 39.75 | 14/0, 1e-4 |
| CERR vejiga Dmean | 44.64 | 32.76 | 14/0, 1e-4 |
| CERR recto V75 | 13.29 | 7.67 | 14/0, 1e-4 |
| CERR vejiga V80 | 0.00 | 0.23 | 2/10, 0.006 |
| CERR PTV HI | 0.07 | 0.10 | 0/14, 1e-4 |

Con v2 desaparecen los costos de v1 en vejiga V80 (0.72 → 0.18) y en puntos calientes del PTV (V107 0.83 → 0.03).

### Curva calidad-tiempo TRT v2 (`curve_trt.png`, `curve_trt.csv`)

| tiempo (s) | z | GS+HD v2 |
|---|---|---|
| 8 | -0.0624 | -0.0805 |
| 10 | -0.0629 | -0.0824 |
| 30 | -0.0640 | -0.0894 |
| 60 | -0.0640 | -0.0913 |

A igual tiempo GS+HD mejor en 31/35 instancias a 5 s (todas sus corridas admisibles en 35; p = 3e-7), 37/40 a 10 s, 40/40
a 30 s. Primer plan admisible: mediana 1.3 s (z) y 2.7 s (GS+HD), máximo 2.8 y 6.0 s.
Tiempos medidos con 4 corridas en paralelo en 4 CPU; conviene re-medirlos en una corrida final limpia.

### Comparación con el paper rechazado (CERR, `gs_relu` sin dosis alta, recalculado desde la dosis)

| | gs_relu | D95 | Dmax | Dmean vejiga | Dmean recto | V75 recto | tiempo (s) |
|---|---|---|---|---|---|---|---|
| paper GS2 (reproducido, 10 semillas) | -0.0710 | 72.21 | 79.62 | 32.60 | 41.08 | | 5.3 |
| paper z (`mse76`, tabla del paper) | -0.0175 | 72.7 | 78.3 | 44.1 | 52.5 | | |
| z irace (sin bug) | -0.0148 | 73.75 | 79.39 | 44.64 | 51.82 | 13.3 | 2.7 |
| GS v2 sin dosis alta | -0.0785 | 72.20 | 78.70 | 32.50 | 39.31 | 13.3 | 6.5 |
| GS+HD v2 | -0.0774 | 72.20 | 78.51 | 32.76 | 39.75 | 7.7 | 8.8 |

## Línea base convexa: FMO + redondeo entregable, y FMO + ILS GS+HD

`fmo_baseline.py` (`run_fmo_baseline.sh`): LP (HiGHS) con el objetivo GS+HD y la cobertura como CVaR inferior (media del
5% más frío del PTV ≥ 72.2, Romeijn et al. 2006, implica D95 ≥ 72.2); plan entregable en el modelo del solver: filas
unimodales (regresión L2), ≤ 5 niveles enteros por estación (k-means 1-D), escalado mínimo hasta D95 ≥ 72.2. El ILS GS+HD v2
parte de ese plan (`--initial-plan`). `fmo_table.py`; tiempos con 4 procesos en paralelo (el LP tarda 50-150 s).

CERR (14 instancias):

| método | no adm. | GS+HD media | mejor/peor que FMO+ILS | p | tiempo (s) |
|---|---|---|---|---|---|
| z (irace) | 0/42 | -0.0053 | 0/14 | 1.2e-04 | 2.7 |
| ILS GS+HD (uniforme) | 0/42 | -0.0756 | 0/14 | 1.2e-04 | 8.8 |
| FMO continua (no entregable) | 0/14 | -0.1173 | 14/0 | 1.2e-04 | 135.4 |
| FMO redondeada (entregable) | 0/14 | -0.0741 | 0/14 | 1.2e-04 | 135.6 |
| FMO + ILS GS+HD | 0/42 | -0.1094 |  |  | 147.8 |

TRT prueba sin TRT004 (40 instancias):

| método | no adm. | GS+HD media | mejor/peor que FMO+ILS | p | tiempo (s) |
|---|---|---|---|---|---|
| z (irace) | 0/80 | -0.0585 | 0/40 | 1.8e-12 | 2.4 |
| ILS GS+HD (uniforme) | 0/120 | -0.0794 | 0/40 | 1.8e-12 | 7.9 |
| FMO continua (no entregable) | 0/40 | -0.1205 | 25/15 | 7.5e-01 | 63.5 |
| FMO redondeada (entregable) | 0/40 | -0.0477 | 0/40 | 1.8e-12 | 63.7 |
| FMO + ILS GS+HD | 0/120 | -0.1229 |  |  | 72.9 |

El ILS desde intensidad uniforme queda lejos de las buenas soluciones: la FMO redondeada es comparable (CERR) o peor (TRT),
pero FMO + ILS es mejor que todo lo demás (14/14 y 40/40 vs ILS uniforme) y alcanza o supera la FMO continua (que usa la
restricción conservadora CVaR; el ILS trabaja con el D95 exacto). A igual tiempo (~60 s) el ILS uniforme llega a -0.091 en TRT.

Indicadores clínicos FMO + ILS vs z (TRT sin TRT004; `indicators_fmo_*.csv`, `dvh_fmo_*.png`): recto Dmean 25.7 vs 41.2,
V70 11.0 vs 16.9, V75 5.1 vs 7.0 (todas 39-40/40); vejiga Dmean 30.5 vs 37.8. Pero el PTV tiene puntos calientes:
V107% 17.0 vs 0.02 (0/37), D2 83.5 vs 79.0, HI 0.18 vs 0.11, y vejiga V80 5.4 vs 0.2 (dentro de RTOG < 15%). En CERR no
aparece (V107 = 0, HI 0.08 vs 0.07). El GS solo controla el PTV con el Dmax (peso 0.25, lineal): con un optimizador fuerte
el objetivo cambia homogeneidad del PTV por dosis en órganos. Falta un criterio de puntos calientes del PTV
(p. ej. D2 ≤ 107% = 81.3 Gy, ICRU 83).

## Criterio de puntos calientes del PTV (FMO + ILS, banco de entrenamiento)

`run_ptv_sweep.sh`: GS+HD + `@Dhigh 2 2 0 81.32 w` (media del 2% más caliente del PTV ≤ 107% de 76 Gy, ICRU 83), FMO
y FMO + ILS con el mismo GS; 20 TRT × 2 semillas, `indicator_table.py --exclude TRT004`:

| variante | no adm. | HI | V107 | R Dmean | R V70 | R V75 | B Dmean | B V80 |
|---|---|---|---|---|---|---|---|---|
| FMO + ILS, GS+HD | 0/32 | 0.180 | 15.73 | 26.09 | 11.15 | 5.11 | 30.53 | 5.18 |
| + PTV w = 0.25 | 0/32 | 0.144 | 5.50 | 27.71 | 12.37 | 5.06 | 31.06 | 2.39 |
| **+ PTV w = 0.5** | 0/32 | 0.127 | 1.42 | 28.88 | 13.39 | 5.58 | 31.41 | 1.18 |
| + PTV w = 1.0 | 0/32 | 0.148 | 8.61 | 28.75 | 13.76 | 7.39 | 31.26 | 2.90 |
| z (irace) | 0/32 | 0.114 | 0.02 | 41.06 | 16.57 | 6.71 | 37.79 | 0.10 |

Elegido w = 0.5 (`eval_functions/hd/gs_*_ptv_0.5.txt`): V107 1.4% (D2 ≤ 107% en promedio), HI cerca de z, y aún ~12 Gy menos
de Dmean de recto. w = 1.0 no es monótono (peor que 0.5); pendiente de revisar.

## Validación final: FMO + ILS con GS+HD+PTV (w = 0.5)

`run_final_ptv.sh`: FMO (`--scores gs_oar_ptv_0.5`) → plan entregable → ILS (warm start, 3 semillas), vs ILS desde
intensidad uniforme con el mismo GS; GS = `gs_oar_ptv_0.5` (`fmo_table.py`), TRT sin TRT004.

| método | CERR GS | CERR t (s) | TRT GS | TRT t (s) |
|---|---|---|---|---|
| z (irace) | -0.022 | 2.7 | -0.071 | 2.4 |
| ILS uniforme | -0.100 | 10.4 | -0.103 | 8.6 |
| FMO continua (no entregable) | -0.160 | 297 | -0.132 | 163 |
| FMO redondeada | -0.058 | 298 | +0.005 | 163 |
| **FMO + ILS** | **-0.138** | 311 | **-0.124** | 173 |

Todo admisible. FMO + ILS mejor que ILS uniforme en 14/14 (CERR) y 38/40 (TRT); en TRT empata con la FMO continua (30/10, p = 0.42).

Indicadores vs z (`indicators_ptv_*.csv`, `dvh_ptv_*.png`):
- CERR: recto Dmean 31.1 vs 51.8, V75 6.9 vs 13.3; vejiga Dmean 31.1 vs 44.6; PTV HI 0.06 vs 0.07, V107 0, D2 76.1 vs 78.3.
- TRT: recto Dmean 28.5 vs 41.2 (40/0), V70 13.3 vs 16.9, V75 5.6 vs 7.0; vejiga Dmean 31.3 vs 37.8. Costo: PTV
  V107 1.25 vs 0.02, HI 0.13 vs 0.11, Dmax 81.4 vs 80.6, vejiga V80 1.4 vs 0.2 (todo dentro de RTOG 0415 / ICRU 83 en promedio).
- D95 queda justo en 72.2 (el GS no premia sobrecobertura); z cubre más (72.9-73.8).
- Con TRT004 (no admisible para z en 20/100) los puntos calientes suben: V107 12.2 (FMO+ILS) vs 11.5 (ILS uniforme) vs 2.7 (z).

## Ablación del método final (FMO + ILS, GS+HD+PTV)

`run_ablation_final.sh` + campañas reutilizadas; `ablation_table.py --scores gs_oar_ptv_0.5.txt`, 3 semillas, 10k
evaluaciones, todo admisible. GS medio (mejor/peor que el método completo):

| variante | CERR (14) | TRT sin TRT004 (40) |
|---|---|---|
| completo (FMO + ILS) | -0.1377 | -0.1241 |
| − `@` (términos de dosis alta siempre) | -0.1332 (0/14) | -0.1111 (0/40) |
| − swap | -0.1215 (0/14) | -0.0965 (1/39) |
| − rescate | -0.1377 (0/0) | -0.1241 (0/0) |
| − guía por gradiente (y swap) | -0.1008 (0/14) | -0.0633 (0/40) |
| − inicio FMO (ILS desde uniforme) | -0.1003 (0/14) | -0.1029 (2/38) |
| − ILS (FMO redondeada) | -0.058 | +0.005 |
| − criterio PTV (FMO + ILS con GS+HD)* | -0.1359 (3/11) | -0.1061 (4/36) |

Todas las diferencias p ≤ 1e-4 salvo − PTV en CERR (p = 0.08) y − rescate (idéntico).
- El rescate nunca actúa partiendo de la FMO (el plan inicial ya es admisible): sobra en el método final; solo
  importa desde intensidad uniforme (ablación anterior: 2/42 no admisibles en CERR sin él).
- La guía por gradiente es el componente que más aporta, luego el swap, la FMO y `@`.
- *− PTV optimiza otro objetivo, así que en el GS final pierde por construcción; su efecto se mide en los
  indicadores (PTV V107 17% → 1.25%, HI 0.18 → 0.13 en TRT).
- Tiempos no comparables (campañas corridas con distinta carga de la máquina); pendiente medirlos limpios.

## Curvas calidad-tiempo finales (GS final, tiempos de CPU limpios)

`run_curve_final.sh`: un hilo, sin otras corridas en paralelo, 50 000 evaluaciones, 3 semillas. TRT sin TRT004.
GS promedio (columna 9 del conv). "con FMO" suma el tiempo de CPU de la FMO y del redondeo de cada instancia
(CERR ≈ 338 s, TRT ≈ 187 s en promedio sin TRT004; campaña `curvef_fmo_*@fmo_ptv_cpu`).

| t (s) | z CERR | ILS unif. CERR | FMO+ILS CERR | z TRT | ILS unif. TRT | FMO+ILS TRT |
|---|---|---|---|---|---|---|
| 5 | | | −0.135 | −0.072 | | −0.119 |
| 10 | | −0.101 | | −0.074 | −0.105 | −0.124 |
| 60 | −0.029 | −0.116 | −0.142 | −0.076 | −0.117 | −0.133 |
| total con FMO (≈ 400-500 s) | | | −0.142 | | | −0.133 |

- A igual número de evaluaciones, FMO+ILS domina siempre: con 2 500 evaluaciones ya supera al ILS uniforme con 50 000.
- z se estanca muy pronto (CERR −0.029, TRT −0.076).
- Contando el tiempo de la FMO, FMO+ILS entrega su primer resultado tras unos 400 s. El ILS uniforme termina antes
  (≈ 60 s) porque lo corta el presupuesto de evaluaciones: falta una comparación a igual tiempo total (ILS uniforme
  largo, ~400k evaluaciones).
- Figuras: `curve_final_cerr.png`, `curve_final_trt.png` (`plot_curve.py --xlog`); datos en `curve_final_{cerr,trt}.csv`.

### A igual tiempo total: ILS uniforme largo (`run_curve_long.sh`, 400 000 evaluaciones)

CERR 3 semillas, TRT 1 semilla (sin TRT004). GS promedio:

| t total (s) | ILS unif. largo CERR | FMO+ILS CERR | ILS unif. largo TRT | FMO+ILS TRT |
|---|---|---|---|---|
| 60 | −0.117 | | −0.116 | |
| 400 | −0.124 | −0.142 | −0.123 | −0.132 |
| 800 | −0.125 | −0.142 | −0.124 | −0.133 |

El ILS uniforme se estanca (≈ +0.008 entre 60 y 800 s) muy por encima de FMO+ILS: la ventaja viene del punto de
partida, no del tiempo. Figuras `curve_final_{cerr,trt}.png` (z, ILS uniforme largo, FMO+ILS con la FMO).
- En las figuras, la curva FMO+ILS es la curva del ILS desplazada por el tiempo medio de la FMO (`curve.mean_offset`):
  así se ven todos los puntos. Con desplazamiento por instancia solo hay valor promedio cuando todas terminaron su FMO.
- Bandas (`plot_curve.py --band`): IC 95% de la media sobre instancias. En TRT la dispersión entre instancias
  (sd ≈ 0.033) es mayor que la diferencia entre métodos, así que las bandas se traslapan; la comparación es pareada:
  al tiempo FMO + 60 s, FMO+ILS − ILS uniforme = −0.0105 ± 0.0044 (IC 95%), gana en 30/40 instancias (TRT) y
  −0.0182 ± 0.0022, 14/14 (CERR). TRT de prueba sin TRT004 = 40 instancias.

### Curvas por instancia (TRT, `plot_curve_instances.py` → `curve_instances_trt.png`)

GS final al terminar FMO+ILS (media de 3 semillas) vs ILS uniforme largo al mismo tiempo total, por paciente:
- TRT001 (FMO ≈ 210 s): FMO+ILS gana 10/10 (≈ −0.095 vs −0.082).
- TRT002 (FMO ≈ 370 s): **ILS uniforme gana 8/10** (≈ −0.117 vs −0.107). FMO+ILS se estanca en un óptimo peor;
  el plan redondeado es malo (GS > 0 en 7/10).
- TRT003 (FMO ≈ 30 s): FMO+ILS gana 9/10 (≈ −0.179 vs −0.168).
- TRT005 (FMO ≈ 140 s): FMO+ILS gana 10/10 (≈ −0.150 vs −0.121).

## FMO con muestreo de vóxeles (`run_fmo_sample.sh`, `fmo_sample_table.py`)

El LP se resuelve con una fracción aleatoria (semilla fija) de los vóxeles de cada estructura; el redondeo y todas
las evaluaciones usan todos los vóxeles. Luego ILS 50 000 evaluaciones, 3 semillas. GS final (tiempo de CPU de la FMO):

| | completa | 25% | 10% | 5% |
|---|---|---|---|---|
| CERR | −0.142 (338 s) | −0.142 (23 s) | −0.138 (5 s) | −0.141 (2 s) |
| TRT001 | −0.094 (212 s) | −0.092 (15 s) | −0.088 (4 s) | −0.088 (1.5 s) |
| TRT002 | −0.107 (366 s) | −0.107 (26 s) | −0.106 (7 s) | −0.102 (2.4 s) |
| TRT003 | −0.179 (31 s) | −0.178 (4 s) | −0.175 (1 s) | −0.167 (0.5 s) |
| TRT005 | −0.151 (140 s) | −0.150 (11 s) | −0.145 (3 s) | −0.139 (1 s) |

Con 25% la FMO es ≈ 15× más rápida y el GS final no difiere significativamente (Wilcoxon pareado: CERR +0.0007, p = 0.50; TRT +0.0012, p = 0.16). La FMO continua con muestra suele no cumplir D95 con
todos los vóxeles; el redondeo lo corrige con un escalamiento algo mayor.

## Reinicios con FMO rápida (`run_restarts.sh`, `restart_table.py`)

FMO 10% de vóxeles, semilla de ILS 1, 50 000 evaluaciones de ILS en total. A = 1 FMO + ILS 50 000; B = mejor de 4
(FMO con muestra distinta + ILS 12 500); C = 4 × (FMO + ILS 2 500), la mejor sigue con ILS 40 000. Tiempo = FMOs + ILS.

| grupo | A | B | C | C mejor que A | p (C vs A) |
|---|---|---|---|---|---|
| CERR (14) | −0.1367 (68 s) | −0.1366 (86 s) | **−0.1424** (83 s) | 10/14 | 0.025 |
| TRT (40) | −0.1291 (54 s) | −0.1266 (65 s) | **−0.1314** (65 s) | 25/40 | 0.041 |
| TRT002 | −0.1068 | −0.1034 | −0.1069 | 5/10 | 0.92 |

B (repartir el presupuesto) empeora; C (elegir el arranque con un ILS corto y seguir uno largo) mejora: en CERR iguala
a la FMO completa (−0.142) en 83 s en vez de ~400 s. No arregla TRT002.

## TRT002 y el redondeo de la FMO (`rounding_diag.py`)

En TRT002 la FMO continua es buena (−0.12, Dmax 79) pero el plan redondeado tiene puntos calientes en el PTV (Dmax ≈ 90)
que el ILS no deshace (FMO+ILS −0.107 vs ILS uniforme −0.116). La pérdida viene sobre todo de la regresión unimodal de
las filas (fluencias multimodales), luego de la cuantización a 5 niveles. El muestreo de vóxeles agrega un efecto
menor (deja fuera vóxeles calientes). Variantes de la FMO:
- `--unimodal`: segundo LP con filas monótonas hacia la moda de la regresión unimodal (doble de tiempo de FMO).
- `--ptv-full`: muestrea solo los órganos de riesgo; mejora la FMO pero cuesta 540 s en TRT002_01 (descartado).
- `--augment`: agrega vóxeles calientes/fríos del PTV al segundo LP; empeora (descartado).
- `--tv λ`: penalización de variación total a lo largo de las filas. Con λ = 1e-4 (elegido en 2 instancias de
  prueba; se calibra en el banco con `run_fmo_tv.sh`): TRT002_01 −0.118 y TRT005_01 −0.158 tras el ILS.

### FMO unimodal en todas las instancias (`run_fmo_unimodal.sh`, 25% de vóxeles, 3 semillas)

| grupo | FMO 25% + ILS | FMO 25% unimodal + ILS | gana | p | FMO (s) |
|---|---|---|---|---|---|
| CERR | −0.1415 | −0.1422 | 9/14 | 0.33 | 22 → 44 |
| TRT (40) | −0.1317 | −0.1363 | 33/40 | <0.001 | 14 → 26 |
| TRT001 | −0.0918 | −0.1000 | 10/10 | 0.002 | |
| TRT002 | −0.1073 | −0.1107 | 8/10 | 0.03 | |
| TRT003 | −0.1780 | −0.1764 | 5/10 | 0.38 | |
| TRT005 | −0.1495 | −0.1580 | 10/10 | 0.002 | |

## FMO con penalización de variación total (VT), muestreo 25%

LP de la FMO con término λΣ|x_{j+1}−x_j| a lo largo de cada fila (`fmo_baseline.py --tv λ`, `run_fmo_tv.sh`).
λ se calibró en `bank_trt20.txt` (2 semillas): 3e-5 → −0.13967, 1e-4 → −0.13918, 3e-4 → −0.13435; se eligió **3e-5**.
Prueba: FMO `fmo_tv_s0.25`, campañas `curves0.25tv_fmo_{cerr,trt}`, 50k evaluaciones, 3 semillas (TRT004 excluido).

| grupo | n | base 25% | unimodal 25% | VT 25% | t FMO (base/uni/VT, s) | VT < base | VT < uni |
|---|---|---|---|---|---|---|---|
| CERR | 14 | −0.1415 | −0.1422 | **−0.1514** | 23 / 44 / 23 | 14/14 | 14/14 |
| TRT001 | 10 | −0.0918 | −0.1000 | **−0.1047** | 15 / 30 / 18 | 10/10 | 9/10 |
| TRT002 | 10 | −0.1073 | −0.1107 | **−0.1149** | 26 / 47 / 26 | 9/10 | 8/10 |
| TRT003 | 10 | −0.1780 | −0.1764 | **−0.1841** | 4 / 8 / 5 | 9/10 | 9/10 |
| TRT005 | 10 | −0.1495 | −0.1580 | **−0.1598** | 11 / 21 / 11 | 10/10 | 8/10 |

Wilcoxon pareado: CERR VT vs base y VT vs unimodal p=1.2e-4; TRT VT vs base p=1.2e-9, VT vs unimodal p=5.8e-7.
VT mejora en todos los grupos sin costo de tiempo (la FMO unimodal lo duplica). En TRT002 llega a −0.115 en ~90 s,
igual que el ILS uniforme a ~400 s. Curvas: `curve_versions_{cerr,trt}.png`.

## FMO con VT y muestreos menores (10%, 5%)

`run_fmo_tv_sample.sh`: λ=3e-5, FMO `fmo_tv_s{0.1,0.05}`, campañas `curves{0.1,0.05}tv_fmo_{cerr,trt}`, 50k evaluaciones, 3 semillas.
Antes, el solver del LP no daba ganancia: medido solo el LP (MPS de equidist00 / TRT002_01), HiGHS simplex dual 20.0/23.7 s,
simplex primal 44/40 s, IPM tol 1e-4 sin crossover 31.5/22.8 s, SoPlex (vía SCIP) 25.9/27.8 s; PDLP no terminó en >2 min.

| grupo | VT 25% | VT 10% | VT 5% | base 25% (sin VT) | t FMO (25/10/5, s) |
|---|---|---|---|---|---|
| CERR | −0.1514 | **−0.1519** | −0.1517 | −0.1415 | 23 / 6 / 2 |
| TRT001 | **−0.1047** | −0.1037 | −0.1028 | −0.0918 | 18 / 5 / 2 |
| TRT002 | **−0.1149** | −0.1129 | −0.1125 | −0.1073 | 26 / 7 / 3 |
| TRT003 | **−0.1841** | −0.1779 | −0.1754 | −0.1780 | 5 / 1 / 1 |
| TRT005 | **−0.1598** | −0.1594 | −0.1565 | −0.1495 | 11 / 3 / 1 |

Wilcoxon (mismo número de evaluaciones): CERR VT10 vs VT25 p=0.27, VT5 vs VT25 p=0.72. TRT VT10 vs VT25 −0.1385 vs −0.1408 p=0.006;
VT5 −0.1368 p=2e-7. Todas las variantes con VT superan a la base sin VT (p<1e-4).
En tiempo (curvas `curve_tvsample_{cerr,trt}.png`), VT 10% es igual o mejor que VT 25% en todo instante en CERR, TRT001 y TRT005
y llega al mismo valor ~15 s antes; la pérdida al final se concentra en TRT003 y en menor medida TRT002.

## LP de niveles en el redondeo (VT 10%)

`fmo_baseline.py --level-lp` (`run_fmo_tvl.sh`): tras escalar el plan redondeado, un LP (una variable por estación y nivel,
asignación de beamlets fija, orden de los niveles preservado → filas unimodales) reoptimiza los valores de los niveles;
luego redondeo entero y nuevo escalado; se queda con el plan de menor GS. Redondeo: ~0.2 s → 0.4–1.1 s.
FMO `fmo_tvl_s0.1`, campañas `curves0.1tvl_fmo_{cerr,trt}`, 50k evaluaciones, 3 semillas.

| grupo | plan inicial VT10 → +LP | final VT 10% | **VT 10% + LP niveles** | VT 25% |
|---|---|---|---|---|
| CERR | −0.1295 → −0.1322 | −0.1519 | **−0.1526** | −0.1514 |
| TRT001 | −0.0623 → −0.0742 | −0.1037 | **−0.1056** | −0.1047 |
| TRT002 | −0.0488 → −0.0672 | −0.1129 | **−0.1163** | −0.1149 |
| TRT003 | −0.0569 → −0.0569 | −0.1779 | −0.1779 | **−0.1841** |
| TRT005 | −0.1166 → −0.1225 | −0.1594 | **−0.1607** | −0.1598 |

Wilcoxon: TRT VT10+LP vs VT10 −0.1401 vs −0.1385 p=0.001; vs VT25 −0.1408 p=0.74. CERR vs VT10 p=0.25, vs VT25 p=0.10.
En TRT003 el LP de niveles nunca mejora el plan (se queda el original): ahí sigue la brecha con VT 25%.
Curvas: `curve_levellp_{cerr,trt}.png`.

## Muestreo con piso de vóxeles (10%, al menos 6000) + VT + LP de niveles

`fmo_baseline.py --sample-min 6000` (`run_fmo_tvlm.sh`): la fracción se sube para que el LP tenga al menos 6000 vóxeles
(TRT003 ~24%, TRT001 ~15%, CERR/TRT005 ~11%, TRT002 10%). FMO `fmo_tvlm_s0.1`, campañas `curves0.1tvlm_fmo_{cerr,trt}`.
El piso 6000 se eligió mirando TRT003 (instancias de prueba): justificar como tamaño mínimo del LP o calibrar en el banco.

| grupo | VT 10% + LP | **VT 10%≥6000 + LP** | VT 25% | t FMO (s) |
|---|---|---|---|---|
| CERR | −0.1526 | −0.1525 | −0.1514 | 9 |
| TRT001 | −0.1056 | **−0.1065** | −0.1047 | 9 |
| TRT002 | −0.1163 | −0.1163 | −0.1149 | 9 |
| TRT003 | −0.1779 | **−0.1832** | −0.1841 | 5 |
| TRT005 | −0.1607 | −0.1604 | −0.1598 | 4 |

Wilcoxon: TRT vs VT10+LP −0.1416 vs −0.1401 p=0.019; vs VT25 −0.1408 p=0.20. CERR vs VT10+LP p=1, vs VT25 p=0.22.
Curvas de todas las versiones: `curve_final2_{cerr,trt}.png`.

## Método final v3 y su ablación (`run_final_v3.sh`, `ablation_v3.py`)

Método: FMO con VT (λ=3e-5), muestreo 10% con piso de N vóxeles, LP de niveles en el redondeo, + GS ILS.
Piso calibrado en `bank_trt20.txt` (2 semillas, 50k): 3000 → −0.13965, 6000 → −0.13867, 10000 → −0.13957; se eligió
**3000** (diferencias del orden del ruido del muestreo). FMO + redondeo: CERR 5.9 s (máx 7.0), TRT 4.0 s (máx 7.5).
Ablación: 3 semillas, TRT sin TRT004; componentes de la FMO con 50k evaluaciones, del ILS con 10k (como la anterior).
− muestreo: resultado previo (FMO completa vs 25%, equivalentes: p=0.50 CERR, p=0.16 TRT; 25% ~15× más rápida).

| variante | CERR (14) | TRT (40) |
|---|---|---|
| **completo (50k)** | **−0.1526** | **−0.1409** |
| − VT | −0.1499 (3/11, p=0.011) | −0.1337 (6/34, p=9e-8) |
| − LP de niveles | −0.1519 (2/4, p=0.25) | −0.1392 (5/18, p=0.002) |
| − piso (10% sin piso) | idéntico (todas >30k vóxeles) | −0.1401 (3/7, p=0.28) |
| − inicio FMO (ILS uniforme, 50k) | −0.1164 (0/14, p=1e-4) | −0.1166 (1/39, p=4e-12) |
| − ILS (FMO redondeada) | −0.1322 (0/14, p=1e-4) | −0.0910 (0/40, p=2e-12) |
| **completo (10k)** | **−0.1500** | **−0.1357** |
| − `@` | −0.1471 (0/14, p=1e-4) | −0.1298 (0/40, p=2e-12) |
| − swap | −0.1438 (0/14, p=1e-4) | −0.1230 (0/40, p=2e-12) |
| − guía por gradiente | −0.1393 (0/14, p=1e-4) | −0.1102 (0/40, p=2e-12) |

(mejor/peor que el completo; Wilcoxon pareado por instancia.) Todos los componentes aportan salvo el piso, que puede
omitirse del método (queda "muestreo 10%"). Curvas: `curve_final3_{cerr,trt}.png` (el método final domina a todas las
versiones en todo instante; en TRT002 llega a −0.116 en ~60 s, lo que el ILS uniforme logra en ~500 s).

## Cobertura igualada: D50 >= 76 Gy (run_coverage.sh)

Método final con criterio de admisibilidad extra `D 50 2 76.0` (ICRU 83) en el GS del FMO, de la búsqueda y de la
evaluación (`eval_functions/hd/gs_{ils,oar}_ptv_0.5_d50.txt`); 50k, 3 semillas, con dosis. En los conv, gs_oar es la columna 10.
GS extendido recalculado desde los .fm (gscore.py), TRT sin TRT004:

| | CERR (14) | TRT (40) |
|---|---|---|
| z2 (irace, GS final) | -0.0294 (42/42 adm) | -0.0605 (118/120 adm) |
| v3 (sin criterio) | +1.016 (0/42 adm) | +0.676 (34/120 adm) |
| v3d50 | **-0.1277** (42/42) | **-0.1350** (120/120) |

v3d50 mejor que z2 en 54/54 instancias. TRT004: v3d50 admisible 30/30 (-0.135), z2 0/30.
Bajo el GS estándar v3d50 pierde poco: CERR -0.1277 vs -0.1526 (v3), TRT -0.1350 vs -0.1409.

Indicadores z2 → v3d50 (indicators_v3d50z2_*.csv; tabla paper/tables/coverage.tex):
- D50 PTV 76.2 → 76.0 (CERR), 77.1 → 76.5 (TRT).
- Dmean recto 44.2 → 28.6 y 34.8 → 27.5; vejiga 45.5 → 30.1 y 38.2 → 30.6.
- V75 recto 11.0 → 10.4 (CERR), 4.9 → 5.5 (TRT, peor); V75 vejiga 12.7 vs 13.1 (p=0.54), 18.3 → 17.1.
- Recto V70 TRT 10.3 → 11.8 (peor). D98 69.8 vs 71.0 (CERR), 69.3 vs 70.2 (TRT).
- Respecto de v3: subir D50 a 76 baja aún más la Dmean (30.2 → 28.6) pero sube V75 recto/vejiga (5.0 → 10.4, 6.8 → 13.1 en CERR).

## Segmentos y MU (run_plans.sh, plan_stats.py)

Reejecución de z2, v3_fm y v3d50 guardando el plan final (--plan); el solver es determinista: los 486 conv coinciden
con los originales. Segmentos = niveles positivos distintos por estación (filas unimodales: verificado en todos);
MU = suma del máximo por estación (unidades de intensidad). TRT sin TRT004.

| | CERR z2 | CERR v3 | CERR v3d50 | TRT z2 | TRT v3 | TRT v3d50 |
|---|---|---|---|---|---|---|
| segmentos (máx 25) | 24.5 | 22.5 | 22.3 | 24.9 | 24.5 | 24.6 |
| MU | 80.3 | 80.6 (p=1.0) | 80.5 | 84.1 | 92.8 (p=2e-6) | 93.4 |
| apertura media (beamlets) | 34.9 | 25.6 | 25.8 | 29.3 | 25.8 | 26.2 |

## Caso público CORT (próstata) — run_cort.sh, run_cort2.sh

Instancia generada con pyRadPlan (port de matRad; venv en el scratchpad, `experiments/cort/build_cort.py`):
PROSTATE.mat de matRad, 5 haces (0,72,144,216,288), beamlets de 10 mm (545), grilla de 3 mm, PTV_68 como único
blanco (68 Gy; PTV_56 no se usa), estructuras 0 vejiga, 1 recto, 2 PTV_68, 3 cabezas femorales, 4 cuerpo (muestra de
20000 vóxeles con dosis). Las dosis se escalan para que intensidad uniforme 14 dé 68 Gy medios en el PTV. (Ojo: los
índices de los VOI van en orden numpy/C, el orden de las filas de la dij.)
z: parámetros reajustados (z2) escalados por 68/76; cabezas y cuerpo con w=1, zmax 30 y 20. 10 semillas, 50k.
Indicadores: `experiments/cort/cort_indicators.py` (Mann-Whitney sobre semillas).

GS v1 (`gs_*_cort.txt`: criterios principales ×68/76 + Dmean cabezas/30 (0.0625), @Dhigh5 cabezas ≤50 (0.125), Dmean cuerpo/20 (0.0625)):
GS −0.29 vs −0.22 (z); recto Dmean 39.4 vs 32.0 (peor), V58 46.7 vs 10.3; vejiga 32.4 vs 33.2; cabezas Dmean 1.8 vs 11.3;
cuerpo Dmean 7.7 vs 7.6; PTV HI 0.08 vs 0.14; MU 126 vs 113. → el GS cambia recto por cabezas femorales.

GS v2 (`gs_*_cort2.txt`: criterios principales ×68/76 + cabezas solo restricción dura D5 ≤ 50 (peso 0.01), cuerpo fuera):
GS −0.15 vs −0.11; recto Dmean 31.1 vs 32.0 (p=0.003), V58 22.4 vs 10.2 (peor), V67 0.1 vs 0.4; vejiga Dmean 27.4 vs 33.1,
V67 10.7 vs 16.2; cabezas Dmean 19.8 vs 11.4, D2 46.9 vs 35.5; cuerpo Dmean 10.3 vs 7.6, V40 8.5 vs 3.0;
PTV HI 0.09 vs 0.14, V107 0 vs 2.6%; MU 125 vs 114. → mejora vejiga y recto medio llevando dosis a cabezas y cuerpo.
Figuras: experiments/cort_dvh_v1.png, cort_dvh_v2.png. En ambas versiones el método gana en GS; los indicadores
siguen las prioridades del GS (lo que no se penaliza recibe dosis).
Paper: sección "Public case: CORT prostate" con ambas versiones (tabla paper/tables/cort.tex de
experiments/cort/cort_table.py; DVH paper/figs/dvh_cort_v{1,2}.pdf). Se declara que v2 se definió después de ver v1.

## Comparador fuerte: estilo matRad (matrad_baseline.py, run_matrad.sh)

FMO cuadrática (desviación cuadrática PTV, sobredosis cuadrática PTV caliente/vejiga/recto, normalizada por vóxeles;
L-BFGS-B, todos los vóxeles, 0 ≤ x ≤ 28) + estratificación a 5 niveles del máximo de cada haz y secuenciación (Xia-Verhey)
+ normalización a la admisibilidad. irace (scenario-m.txt, banco TRT20, 1500 experimentos), élite 58: wb 0.0056,
wr 0.0171, tb 11.15, tr 19.66, dref 75.71, whot 0.128, dhot 74.42.

| | CERR | TRT (sin TRT004) |
|---|---|---|
| matRad-style | -0.0648 (9.6 s) | -0.0813 (5.6 s) |
| z2 | -0.0294 | -0.0788 |
| propuesto | -0.1526 | -0.1409 |

Propuesto mejor en 54/54; por paciente +0.088 (CERR), +0.091, +0.048, +0.053, +0.046 (TRT001,2,3,5); TRT004 ambos
admisibles: -0.131 vs -0.029. Segmentos 47 / 44 (vs ≤25), MU 112 / 126 (vs 81 / 93).
Indicadores (indicators_matradv3_*.csv): Dmean recto 30.6 vs 30.2 (CERR, p=0.10), 26.6 vs 28.7 (TRT, matRad mejor);
V50-V70 recto menores con matRad; propuesto con muchos menos puntos calientes (PTV V107 8.8% vs 0.8% TRT, Dmax 86.9 vs
79.5) y menores V75/V80 de recto y vejiga.

## Arranque del ILS desde la FMO cuadrática (run_quadstart.sh) — no ejecutado

Prueba en TRT001_01: FMO cuadrática (élite 58) + nuestro redondeo da −0.037, frente a −0.081 de la LP con CVaR
redondeada. Por ser peor el punto de partida, se decidió no correr la campaña (el script queda para referencia).

### Con optimización de pesos de segmentos (--swo 1; irace scenario-m2, élite 59) y MU corregidas

MU = suma de los pesos de los segmentos (antes se contaba el máximo por haz, que subestima cuando un nivel tiene varios
segmentos). Reejecución: matrad_seq_* (élite 58, sin swo) y matrad_swo_* (élite 59: wb 0.0018, wr 0.0228, tb 23.28,
tr 12.74, dref 75.54, whot 30.1, dhot 79.34).

| | CERR | TRT |
|---|---|---|
| seq (sin swo) | -0.0648, 47 segs, MU 212 | -0.0813, 44 segs, MU 220 |
| swo | -0.1063, 42 segs, MU 174 | -0.1212, 43 segs, MU 211 |
| propuesto | -0.1526, ≤25 segs, MU 81 | -0.1409, MU 93 |

swo vs propuesto: CERR 14/14 para el propuesto; TRT 34/40 (6 pierde), p=3e-9. Por paciente +0.046 (CERR), +0.051, +0.011,
+0.006, +0.011 (TRT001,2,3,5); TRT004 -0.131 vs -0.050 (ambos admisibles).
Indicadores (indicators_matradswo_v3_*.csv): recto Dmean 27.5 vs 30.2 (CERR) y 23.6 vs 28.7 (TRT) a favor de matRad+swo,
V50-V70 recto también; propuesto mejor en vejiga (30.9 vs 32.8, 30.7 vs 34.0), V75 recto/vejiga, HI, Dmax, V107.

## Comparador estilo matRad: objetivos alineados al GS y cota de fluencia (irace m3)
irace (scenario-m3, mismo banco y presupuesto 1500, con SWO) pudo agregar dosis media de vejiga/recto, max-DVH del recto
(V(ddvh) <= 15 %) y elegir la cota de fluencia {28, 56, sin cota}. Elite = configuración anterior (P59) con pesos nuevos
mínimos y cota 28. Mejor media en entrenamiento por cota: 28: -0.112, sin cota: -0.096, 56: -0.079.
Test (matrad_m3e1_*, matrad_m3e20_*): elite 1 = swo (CERR -0.106, TRT 50 inst. -0.107); elite 20 (wdvh 3.84) peor:
CERR -0.079, TRT -0.103. Conclusión: se mantiene matrad_swo como comparador.
A tiempo igualado (~10 s): propuesto -0.149 CERR (14/14), -0.135 TRT (26/40) vs swo -0.106/-0.121.

## Respuesta a la reevaluación (2026-12-08): resultados adversos, CORT a D50, IC y reproducibilidad
- Recto V60/V65/V70 peor que z: CERR 0/14 a favor del propuesto (V70 20.6 vs 17.2 %), TRT 14, 10, 8 de 40 a favor
  (V70 13.7 vs 10.3 %). Dentro de RTOG 0415 en promedio. Ahora en abstract, indicadores y conclusión.
- CORT normalizado a D50 = 68 Gy (escala de MU; v2: propuesto x1.014, z x0.982): propuesto D95 65.5 vs 63.5,
  D2 70.6 vs 71.6, vejiga Dmean 27.8 vs 32.5, recto Dmean 31.5 vs 31.4 (p=0.47), recto V58 24.6 vs 8.6 %, V63 8.9 vs
  2.7 %, vejiga V67 14.8 vs 11.8 %, cabezas femorales y cuerpo peores. v1: recto mucho peor (V63 41.6 vs 2.6 %).
- Diferencia matRad-swo menos propuesto (GS): CERR 0.046, IC95 0.042–0.051 (14 configuraciones, 1 paciente);
  TRT 0.020, IC95 0.013–0.026 (40 inst.), bootstrap por paciente (4) 0.008–0.041.
- Dispersión entre semillas (3 por instancia): SD media del GS final 0.001 (CERR), 0.002 (TRT), máx 0.004.
- Reproducibilidad: experiments/summarize_results.py -> experiments/results_summary/ (última línea de cada .conv y
  cada json, comprimido; results/ completo es 5.6 GB); experiments/cort/REPRODUCE.md + CORT.sha256 (fuente, versiones,
  checksums de la instancia de 224 MB).

## matRad real en CORT (Octave 8.4 + IPOPT precompilado, matRad master 008bfd7)
- experiments/cort/matrad/matrad_cort.m: objetivos de PROSTATE.mat (PTV_68 sq. dev. 68, recto/vejiga sq. over 50
  p300, body sq. over 30 p100), PTV_56 eliminado, 5 haces, 10 mm, grilla 3 mm, FMO IPOPT -> Xia 5 niveles -> DAO.
  Bug de matRad: matRad_directApertureOptimization devuelve su entrada; se reconstruye desde optimizer.wResult.
- Motor común: export_dij.m + build_cort_matrad.py -> data/CORTm (485 beamlets); run_cortm.sh (10 semillas).
- GS v2 (mismo motor): propuesto -0.143 [-0.147, -0.136], matRad DAO -0.144, matRad FMO continuo -0.154,
  matRad solo secuenciación -0.115, z -0.115. GS v1: propuesto -0.287, matRad DAO -0.236, z -0.225.
- matRad DAO vs propuesto (v2): recto V58 9.5 vs 31.6 %, vejiga Dmean 26.0 vs 27.4, cabezas femorales 13.6 vs 16.6,
  cuerpo 7.5 vs 9.2; propuesto: HI 0.08 vs 0.13, vejiga V67 8.7 vs 12.1, 25 vs 33 segmentos, 46 vs 135 s.
- Objetivos alineados al GS en matRad (dosis media + max DVH recto): peor (D95 58 Gy, cabezas femorales D2 68 Gy,
  inadmisible en v2).
- Conclusión: en CORT un matRad estándar empata con el método en GS v2 y es clínicamente más equilibrado.

## matRad real en CERR/TRT (mismas matrices de dosis)
- experiments/matrad_real/: export_instance.py (nuestras matrices + posiciones de beamlets -> .mat),
  matrad_generic.m (dij/stf/cst de matRad, FMO IPOPT -> Xia 5 -> DAO; MATRAD_OBJ = objetivos de matrad_baseline),
  eval_real.py (GS normalizado a admisible); run_matrad_real.sh. TRT005_08 y _13: error de matRad (mapeo de hojas).
- Objetivos por defecto (próstata matRad escalados a 76 Gy): DAO CERR -0.007, TRT -0.075 (38 inst.).
  Reimplementación con esos objetivos en equidist00: +0.042 vs matRad -0.004 -> la brecha es de objetivos.
- Objetivos irace P59 (como penalidades de matRad): DAO CERR -0.124 (propuesto -0.153, 14/14 mejor);
  TRT -0.140 vs propuesto -0.140 en 38 inst. (matRad mejor 23/15, p=0.61). Por paciente (matRad - propuesto):
  TRT001 +0.026, TRT002 -0.015, TRT003 -0.006, TRT004 +0.060, TRT005 -0.009.
- matRad: ~31 aperturas (pesos continuos), MU 188 (CERR) / 217 (TRT) vs 81 / 93; 14-17 s en Octave.

## Real matRad with objectives tuned on matRad itself (irace scenario r, 2026-12-08)

irace (`experiments/irace/scenario-r.txt`, same 7 parameters, bank_trt20, 1500 runs of FMO+Xia+DAO, ~1.5 h on 4 cores).
Elite R61: wb 0.0054 wr 0.0055 tb 22.62 tr 17.77 dref 75.62 whot 19.04 dhot 78.39 (training mean −0.127).
Test (`ONLY=irace run_matrad_real.sh`, results `matrad_realr_*`):

| | real matRad P59 | real matRad R61 | proposed |
|---|---|---|---|
| CERR (14) | −0.124 (0/14) | −0.141 (better on 1/14, p=2e−4) | **−0.153** |
| TRT (38, w/o TRT004) | −0.140 (23/15, p=0.61) | **−0.150** (better on 33/38, p=3e−8) | −0.140 |

Per patient (matRad R61 − proposed): CERR +0.012, TRT001 −0.002, 002 −0.017, 003 −0.010, 005 −0.014, TRT004 +0.119.
R61 plans: ~31 apertures, MU 165 (CERR) / 204 (TRT) vs 81/93, 15–18 s. Conclusion: a tuned DAO is slightly better on
4 of 6 patients; the proposed method is better on CERR and TRT004, needs no objective tuning, and gives simpler plans.
Paper updated (table, Real matRad paragraph, abstract, limitations, conclusions).

## Complejidad: GS vs número de aperturas y MU (complexity_curve.py, 2026-12-08)

Propuesto con L = 3..7 niveles por estación (run_levels.sh, 1 semilla; determinista: coincide con la corrida sin --plan)
y matRad real (R61) con L = 2..5 niveles Xia (run_matrad_real_levels.sh). TRT sin TRT004, TRT005_08/_13.

| | CERR aperturas / MU / GS | TRT aperturas / MU / GS |
|---|---|---|
| propuesto L=3 | 14.6 / 76 / −0.147 | 14.9 / 86 / −0.130 |
| propuesto L=5 | 22.5 / 81 / −0.152 | 24.5 / 93 / −0.139 |
| propuesto L=7 | 27.6 / 83 / −0.154 | 32.6 / 97 / −0.144 |
| matRad L=2 | 15.9 / 148 / −0.128 | 15.9 / 193 / −0.129 |
| matRad L=3 | 22.9 / 142 / −0.138 | 22.5 / 194 / −0.144 |
| matRad L=5 | 31.8 / 165 / −0.141 | 31.0 / 203 / −0.150 |

Interpolado por instancia a igual número de aperturas: CERR propuesto mejor en todas (20: −0.150 vs −0.134; 25: −0.154
vs −0.137). TRT: 16 aperturas equivalente (13/24 matRad, p=0.79); 20: matRad mejor 25/38 (p=7e−3); 25: −0.147 vs
−0.139, 31/38 (p=2e−5); 30: 23/25. Las MU no se solapan (76–97 vs 142–207). Figura paper/figs/complexity.pdf.

## matRad con penalización de MU (run_matrad_real_mu.sh, mu_penalty.patch, 2026-12-08)

DAO + λ·Σ pesos de apertura, λ = ρ·f0/MU0 (plan secuenciado), R61, 5 niveles. MU normalizadas a admisibilidad.

| ρ | CERR MU / GS (mejor matRad) | TRT MU / GS (mejor matRad, p) | por paciente TRT (matRad − propuesto) |
|---|---|---|---|
| 0 | 165 / −0.141 (1/14) | 203 / −0.150 (33/38, 5e−8) | −0.002 −0.018 −0.011 −0.013 |
| 0.1 | 114 / −0.142 (1/14) | 142 / −0.149 (34/38) | −0.002 −0.016 −0.009 −0.012 |
| 0.3 | 96 / −0.140 (1/14) | 115 / −0.142 (24/38, p=0.06) | +0.004 −0.008 −0.002 −0.005 |
| 1 | 82 / −0.132 (0/14) | 97 / −0.128 (1/38, 3e−10) | +0.016 +0.009 +0.015 +0.006 |
| 3 | 74 / −0.115 (0/14) | 87 / −0.101 (0/38) | +0.031 +0.037 +0.055 +0.030 |
| propuesto | 81 / −0.152 | 93 / −0.139 | |

→ A igual MU (~93–97) el propuesto es mejor en todos los pacientes (TRT 37/38). matRad gana en TRT solo con ~2x MU.
Paper: párrafo Plan complexity, figura (líneas punteadas), abstract, conclusiones, limitaciones.

Curva fina (ρ = 0.2, 0.5, 0.7, 1.5): TRT 125 MU −0.145 (31/38 matRad mejor); 106 MU −0.137 (12/38, p=0.046 a favor
del propuesto); 103 MU −0.133 (9/38); 93 MU −0.120 (0/38, por paciente +0.014..+0.026). CERR 89–79 MU: −0.137..−0.127.
Cruce en TRT ≈ 110 MU (propuesto 93 MU).
