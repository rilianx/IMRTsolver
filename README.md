IMRTsolver (Global Score)
==

## Descarga e instalación

```
git clone https://github.com/rilianx/IMRTsolver.git .
git checkout -t origin/gscore
cmake .
make
```

Solo se compila el solver basado en intensidades (`src/main/light_solver.cpp`). El resto de los solvers
(DAO, ACO, etc.) está en las ramas `master` y `develop` y en la historia de esta rama.

### Descarga de instancias de prueba

Además puedes descargar instancias de prueba de aquí:

- [Instancias TRT](https://drive.google.com/file/d/1b0SSVEScIgdbimNFrW1u8QvY_McogxLg/view?usp=sharing)
- [Instancias CERR](https://drive.google.com/file/d/1C4V0pAilKPJz0L5JIr4QrGsf1cnF2vH0/view?usp=sharing)

Descomprimelas dentro de la carpeta `data`

```
cd data
tar -xzf equidistant-instances.tar.gz
tar -xzf TRT00X-instances.tar.gz
```

### Caché binario de las instancias

Después de descomprimir las instancias y compilar, conviene convertirlas a binario:

```
./convert_instances.sh        # usa todos los núcleos; ./convert_instances.sh 4 para 4 procesos
```

Para cada archivo de deposición `X.dat` se crea `X.dat.bin` al lado (matriz dispersa, ~40% del tamaño del texto; ~3,4 GB
en total). La carga de una instancia TRT baja de ~1,3 s a ~0,2 s. Los `.bin` no se suben al repositorio (`data/` está en
`.gitignore`). Si falta el `.bin`, o si cambió el tamaño o la fecha de `X.dat`, el solver lee el texto y lo regenera
automáticamente. La conversión está en `src/base/Volume.cpp` (`read_text`, `read_cache`, `write_cache`) y
`./AS --build-cache --file-dep=... --file-coord=...` convierte una sola instancia.

## Comando ejecución

### Ejemplo

```bash
./AS --maxeval=10000 --seed=2 \
--neighborhoods=aperture,intensity \
--epsilon=0.0001 \
--perturbation-size=3 \
--pr-neigh=0.2,1.0 \
--evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --sf=0 --of=1 \
--file-coord=data/Equidistantes/equidist-coord.txt \
--file-dep=data/Equidistantes/equidist00.txt \
--output-file=convergence_file.txt \
--output-fm=output/fluence_map_solution.txt
```

La última línea de la salida estándar es `## Best solution found: <valor>`, el mejor valor de la función objetivo (`--of`).

### Algoritmo

ILS sobre la matriz de intensidades de cada estación (ángulo):

- vecindario `aperture`: cambia la intensidad de un beamlet a la intensidad siguiente/anterior disponible;
- vecindario `intensity`: suma ±1 a todos los beamlets de un nivel de intensidad (o crea un nivel nuevo);
- búsqueda local de primera mejora que recorre los vecindarios en orden (`--pr-neigh` = proporción de cada vecindario que se revisa antes de pasar al siguiente) y acepta movimientos que mejoran la función de búsqueda en al menos `--epsilon`;
- perturbación: `--perturbation-size` movimientos aleatorios a partir de la mejor solución.

### Evaluadores

`--evals` recibe archivos de `eval_functions/`. La primera palabra es el tipo y luego viene un criterio por línea:
`D|Dmean x órgano mínimo máximo peso` (D x = dosis que recibe al menos el x% del órgano; D 00 = dosis máxima).

| tipo | evaluador |
|---|---|
| `gs` | GS: Σ órganos w·v/máx + Σ tumor w·mín/v |
| `gs2`, `gs_ils` | GS2: como GS, pero los términos del tumor desaparecen cuando el plan es admisible |
| `gs_sqr` | GS al cuadrado |
| `gs_relu`, `gs_oar` | tumor: w·max(mín/v−1,0); órganos (solo si es admisible): w·(v/máx−1) |

Otros criterios: `Dlow x` (media del (100−x)% de vóxeles más fríos, versión suave de `D x`). Un criterio precedido por `!`
(p. ej. `!D 00 2 0 81.32 0.25`) es una cota superior dura: si se viola, el plan no es admisible.

Un plan es admisible si cumple los mínimos del tumor; si no, se suma 1. La función de penalización cuadrática F
(`--w`, `--zmin`, `--zmax`) siempre se agrega como último evaluador. `--sf` y `--of` son los índices de la función de
búsqueda y de la función objetivo.

Los órganos se numeran en el orden en que aparecen en el archivo de la instancia: en las instancias CERR
(Equidistantes) y TRT, 0 = vejiga, 1 = recto, 2 = PTV.

### Opciones experimentales

- `--targeted`: una vez que el plan es admisible, los movimientos se exploran ordenados por la mejora que predice una
  aproximación lineal del GS (gradiente respecto de la intensidad de cada beamlet); los demás quedan después, barajados.
- `--sf-mix=λ`: la función de búsqueda es el evaluador `--sf` + λ·F.
- vecindario `swap` (requiere `--targeted`), p. ej. `--neighborhoods=swap,aperture,intensity --pr-neigh=1.0,0.2,1.0`:
  con el plan admisible, baja un beamlet A que alivia los órganos y sube un beamlet B de la misma estación que compensa
  los vóxeles fríos del tumor; los pares se eligen y ordenan con el gradiente (`--swap-candidates`, 6 por estación) y se
  descartan, antes de evaluarlos, los que dejarían el plan no admisible (cálculo exacto: la dosis es lineal en las
  intensidades).

Configuración recomendada (mejor en las 14 instancias CERR que la del paper a igual tiempo; alcanza en 7,5 s la calidad
que la del paper logra en 30 s; curva en `experiments/curve_cerr.png`):

```
./AS --maxeval=10000 --min-delta=1e-5 --perturbation-size=3 --targeted \
--neighborhoods=swap,aperture,intensity --pr-neigh=1.0,0.2,1.0 \
--evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --sf=0 --of=1 \
--file-coord=... --file-dep=...
```

Resultados de estas opciones en `experiments/RESULTS.md`.

### Archivos de salida

- `--output-file`: una línea por movimiento aceptado:
  `evaluaciones;tiempo;valores de los criterios de la OF;valor de cada evaluador;vecindario;epsilon;SF==OF`, y una línea
  final con los mismos valores para la mejor solución (según la OF).
- `--output-fm`: dosis de cada vóxel de la mejor solución, una línea por órgano.

### Opciones

```
./AS --help
```

### irace wrapper

**Instalación**

```
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt

```

**Ejecución**:

```
# python3 wrapper_irace.py <instance> <seed> <mode> <epsilon> <nbi> <psize> <max_eval>
# Example: 
python3 wrapper_irace.py data/Equidistantes/equidist00.txt 1 gs_ils76 0.0001 1.0 3 10000
```

Solo está implementado el modo gs_ils76:

- **Función objetivo ILS**: gs_ils76
- **Función objetivo final**: gs_oar76

### fwk4exps

`fwk4exps/config2025.txt` compara configuraciones del ILS con `fwk4exps/fwk4exps.py`, usando `fwk4exps/wrapper_f4e.py`
(mismos argumentos que `wrapper_irace.py`, ejecutado desde la carpeta `fwk4exps`). Los experimentos anteriores
(irace de `mse76`, comparaciones de 2022, gráficos del paper con F) están en la historia de git.
