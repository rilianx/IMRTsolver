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

# Rama gscore-bao: optimización de ángulos + GS

## Datos por ángulo (`bao_data.py`)

Cada paciente tiene matrices para los 14 conjuntos equidistantes de 5 ángulos, que cubren los 70 ángulos 0..345 cada 5°
(cada ángulo en un solo conjunto). Las columnas de cada ángulo se separan y se arma una instancia del solver para
cualquier conjunto de ángulos (`data/BAO/`, no versionado; el solver lee caches `.dat.bin` generados directamente).

Vóxeles: en CERR todos los conjuntos tienen los mismos. En TRT el PTV es igual, pero recto y vejiga varían entre
conjuntos (vóxeles presentes en todos / unión): TRT001 recto 8499/8500; TRT002 vejiga 48084/53458 (−10%); TRT003
recto 6271/6465 (−3%), vejiga 11132/11365; TRT004 recto 12269/12956 (−5%), vejiga 20836/22968 (−9%); TRT005 recto
21103/21171. Los vóxeles que faltan en algún conjunto reciben dosis altas (no son vóxeles sin dosis), así que se
usa la intersección. Con ella, rearmar un conjunto equidistante reproduce exactamente las dosis originales en esos vóxeles.

Prueba (TRT003, ILS GS+HD+PTV, 10k evaluaciones, semilla 1): original 0-70-140-210-280 −0.157; rearmado (intersección)
−0.148; conjunto no equidistante 0-75-140-215-280 −0.154.

## Búsqueda local en ángulos + ILS (`bao_search.py`)

Instancias: `bao_data.py angles` escribe un archivo (stub + caché) por ángulo y órgano; una instancia es la lista de los
archivos de sus ángulos (el solver los une). `--output-plan` del solver escribe las intensidades del mejor plan.

ILS sobre los ángulos (5 haces, 0..345 cada 5°, separación mínima 20°):
- búsqueda local: mover un haz ±5° o ±10°; cada vecino se evalúa con un ILS corto (1500 evaluaciones, GS+HD+PTV, parámetros
  de `run_final_ptv.sh`) que parte del plan actual (el haz movido toma la intensidad del beamlet más cercano en BEV del haz
  anterior); lotes de 4 corridas en paralelo, cada lote incluye "quedarse" (el mismo ILS corto sin mover ángulos), así un
  movimiento se acepta solo si supera la búsqueda adicional en los ángulos actuales; primera mejora a nivel de lote;
- perturbación: desde el mejor conjunto, mover 1 o 2 haces entre 10° y 30°, búsqueda local, se acepta si mejora al mejor.
- base `fixed`: el mismo presupuesto en ILS cortos encadenados sobre 0-70-140-210-280 (un ILS único de 60k evaluaciones da
  lo mismo: TRT003 −0.166 vs −0.169).

Piloto (`run_bao_pilot.sh`, `bao_table.py`): 6 pacientes desde 0-70-140-210-280, 200k evaluaciones (10k iniciales), 2 semillas:

| variante | CERR | TRT001 | TRT002 | TRT003 | TRT004 | TRT005 | media | mejor/peor que fixed | p (Wilcoxon) | t (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| fixed | -0.115 | -0.078 | -0.123 | -0.168 | -0.087 | -0.119 | -0.115 | | | 70 |
| BAO, perturba 1 haz | -0.156 | -0.080 | -0.107 | -0.257 | -0.207 | -0.185 | -0.165 | 10/2 | 0.012 | 81 |
| BAO, perturba 2 haces | -0.136 | -0.092 | -0.142 | -0.237 | -0.240 | -0.208 | -0.176 | 11/1 | 0.0015 | 84 |

Las mayores ganancias en TRT003-005 (hasta −0.087 → −0.268 en TRT004). Los ángulos finales varían entre semillas (paisaje
multimodal). Defecto: tras perturbar, el mejor conjunto deja de refinarse y los perturbados parten peor (TRT002 s1 con
1 haz termina en los ángulos iniciales con −0.099, peor que fixed −0.123): `--final F` reserva la fracción F del
presupuesto para seguir el ILS en el mejor conjunto.

## CORT próstata (`cort_data.py`)

Dataset CORT (Craft et al. 2014, GigaScience; GigaDB doi 10.5524/100110; `data/CORT`, no versionado). Próstata: 180 haces
coplanares (0..358 cada 2°), beamlets 1×1 cm (~110-160 por haz), dosis CERR. Órganos: vejiga, recto, cabezas femorales,
PTV 68 Gy y PTV 56 Gy (sin los vóxeles del PTV 68). Dosis × 182 (intensidad uniforme 10 en 0-72-144-216-288 → mediana
68 Gy en el PTV 68). GS `eval_functions/cort/`: umbrales de `gs_oar_ptv_0.5` escalados a 68 Gy + cabezas femorales
(Dmean ≤ 30, @Dhigh 5 ≤ 50, RTOG 0415) + puntos calientes de los dos PTV. Hígado: 56 pares gantry/camilla (14 coplanares);
TG119: 5 ángulos; cabeza y cuello: 65 GB, no descargado.

Prueba (semilla 1, 100k): fixed 0-72-144-216-288 −0.358; BAO (pasos ±4°, ±10°) 72-158-212-294-356 −0.380.

### Base "mejor equidistante" y segunda ronda (`run_bao_equi.sh`, `run_bao_v2.sh`)

`bao_equi.py`: ILS desde intensidad uniforme en cada conjunto equidistante (14 en TRT/CERR; 12 en CORT, a = 0, 6, ..., 66)
con 200k/n evaluaciones cada uno; se queda con el mejor. 2 semillas, 200k evaluaciones en total para todos:

| variante | CERR | TRT001 | TRT002 | TRT003 | TRT004 | TRT005 | CORT | mejor/peor que fixed | que equi (6 TRT/CERR) |
|---|---|---|---|---|---|---|---|---|---|
| fixed (0-70-140-…; CORT 0-72-144-…) | -0.115 | -0.078 | -0.123 | -0.168 | -0.087 | -0.119 | -0.353 | | |
| equi (mejor de 14/12) | -0.118 | -0.077 | -0.117 | -0.164 | -0.090 | -0.124 | -0.405 | 9/5 | |
| BAO, perturba 2 haces | -0.136 | -0.092 | -0.142 | -0.237 | -0.240 | -0.208 | **-0.537** | 13/1 | 10/2 (p = 0.002) |
| + fase final 30% | -0.131 | -0.103 | -0.116 | -0.236 | -0.236 | -0.196 | (= p2, bug) | 12/2 | 11/1 (p = 0.002) |

- Elegir el mejor equidistante no gana nada en TRT/CERR (con 14k evaluaciones por conjunto se pierde lo que se gana
  eligiendo); el ranking de 0-70-140-… entre los 14 va de 1° a 13° según paciente y semilla (ruido), salvo TRT004 (malo).
  La ganancia de BAO viene de ángulos no equidistantes.
- CORT: la rotación equidistante importa (mejor 36-108-… −0.42 vs 0-72-… −0.32 a igual presupuesto), y BAO llega a −0.52 y
  −0.56 (54-188-212-324-356, 0-44-154-188-308).
- La fase final no ayuda (6/12 vs sin ella). En CORT p2 y p2f son idénticos por un bug ya corregido (la primera búsqueda
  local usaba todo el presupuesto); en TRT/CERR la primera búsqueda local termina antes, así que esos resultados valen.

### Corrida nueva en los ángulos de BAO (`run_bao_rerun.sh`)

ILS desde intensidad uniforme en los ángulos finales de BAO (p2), mismo esquema y presupuesto que fixed (200k):

| | fixed | BAO | corrida nueva | nueva mejor que BAO | nueva mejor que fixed |
|---|---|---|---|---|---|
| CERR + TRT (12) | -0.115 | -0.176 | -0.180 | 7/12 (p = 0.23) | 12/12 |
| + CORT (14) | -0.149 | -0.227 | -0.235 | 9/14 (p = 0.07) | 14/14 |

Los ángulos son buenos por sí mismos: desde cero, en ellos se llega a lo mismo que BAO (algo mejor en promedio, porque
todo el presupuesto va a las intensidades; con 50k ya está cerca). No hay un efecto fuerte del camino de búsqueda, salvo
TRT001 s1 (BAO −0.109, nueva −0.086). Esquema natural: BAO para elegir ángulos + optimización completa de intensidades.

### Dos fases (`run_bao_2phase.sh`)

BAO con 50k/100k evaluaciones y luego ILS desde cero en los ángulos encontrados con el resto del presupuesto (200k en
total): −0.193 (two50) y −0.199 (two100) frente a −0.227 de p2 (7 pacientes, 2 semillas). Peor: conviene gastar todo el
presupuesto en BAO.

### Competidor: BAO con evaluador FMO (`run_bao_fmobao.sh`) y FMO + redondeo + ILS en los ángulos (`run_bao_fmo.sh`)

Competidor (estilo Cabrera-Guerrero et al. 2018): la misma búsqueda local en ángulos, pero cada conjunto se evalúa con
la FMO (LP sobre 2000 vóxeles por órgano). fmobao: mismo tiempo de reloj que nuestro BAO p2 (~85 s); fmobao300: 300 s.
Luego, en los ángulos de cada método: FMO completa + redondeo entregable + ILS (100k evaluaciones). GS final:

| ángulos | CERR | CORTP | TRT001 | TRT002 | TRT003 | TRT004 | TRT005 | media | p2 mejor/peor | Wilcoxon |
|---|---|---|---|---|---|---|---|---|---|---|
| fijos | -0.147 | -0.573 | -0.101 | -0.110 | -0.174 | -0.128 | -0.147 | -0.197 | 14/0 | p = 0.0001 |
| fmobao (~85 s) | -0.174 | -0.597 | -0.117 | -0.129 | -0.276 | -0.248 | -0.218 | -0.251 | 11/3 | p = 0.003 |
| fmobao300 (300 s) | -0.227 | -0.612 | -0.122 | -0.172 | -0.291 | -0.283 | -0.218 | -0.275 | 8/6 | p = 0.71 |
| p2 (nuestro, ~81 s) | -0.188 | -0.601 | -0.156 | -0.194 | -0.293 | -0.267 | -0.245 | -0.278 | — | — |

A igual tiempo, los ángulos de nuestro BAO (evaluador ILS entregable con arranque en caliente) dan mejores planes
finales que los del competidor con evaluador FMO (11/3, p = 0.003); el competidor necesita ~3.7 veces más tiempo para
empatar. El competidor se queda cerca de los conjuntos equidistantes (en 300 s todavía); el nuestro se aleja más.
FMO + ILS en ángulos de p2 (−0.278) también mejora el BAO p2 solo (−0.227).
