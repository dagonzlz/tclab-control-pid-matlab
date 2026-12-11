# Diseño y análisis de un sistema de control realimentado en TCLab

Proyecto académico en equipo de la Universidad de Costa Rica (2026). Se identificó la dinámica de una planta térmica a partir de datos experimentales y se compararon en MATLAB cuatro estrategias de control en lazo cerrado. La comparación evaluó el seguimiento de la referencia de temperatura, el rechazo de perturbaciones y la robustez. Se utilizó TCLab como modelo a escala de una cámara climática.

![Esquema del lazo de control de temperatura TCLab](figuras/diagrama-tclab.png)

## Modelo y controladores

Se compararon cuatro modelos identificados a partir de datos de lazo abierto. El informe seleccionó el modelo continuo de segundo orden, obtenido con System Identification Toolbox, por su **98,87 % de ajuste** en la comparación global. El punto de operación reportado fue H1 = 75 %, H2 = 25 % y T1 = 55 °C.

```text
P(s) = 0.59923 / [(28.216 s + 1)(2.5214 s + 1)]
```

El script principal evalúa un PID de dos grados de libertad (2GdL), la sintonización de Sung et al., síntesis analítica y un PI discreto obtenido mediante lugar geométrico de las raíces (LGR). En el comparativo consolidado, el caso discreto usa la planta nominal discretizada con retención de orden cero y un periodo de muestreo de 1 s. El informe también describe la identificación de un modelo discreto ARX por mínimos cuadrados.

## Resultados del proyecto

| Estrategia | Sobrepaso (%) | Asentamiento al 2 % (s) | IAE ante perturbación | Sensibilidad máxima |
|---|---:|---:|---:|---:|
| PID Tuner 2GdL | 1,671 | 44 | 3,337 | 1,020 |
| Sung et al. | 14,554 | 85 | 2,932 | 1,082 |
| Síntesis analítica | 0,000 | 91 | 9,687 | 1,023 |
| LGR discreto | 3,598 | 109 | 11,613 | 1,108 |

Valores de simulación reportados en el trabajo académico. Los cuatro indicadores de la tabla se comprobaron numéricamente con una implementación independiente en SciPy. IAE es la integral del error absoluto. El equipo seleccionó **PID Tuner 2GdL** por su equilibrio entre seguimiento, rechazo de perturbaciones, esfuerzo de control y robustez. Sung et al. obtuvo el menor error acumulado ante perturbación.

### Seguimiento de referencia

![Respuesta ante un escalón unitario para cuatro controladores](figuras/seguimiento.webp)

### Rechazo de perturbaciones

![Respuesta ante una perturbación unitaria para cuatro controladores](figuras/rechazo-perturbacion.webp)

### Sensibilidad

![Magnitud de la sensibilidad en frecuencia para los cuatro diseños](figuras/sensibilidad.webp)

## Cómo ejecutar la comparación

Se requiere MATLAB con **Control System Toolbox**. Abrí MATLAB en la raíz del repositorio y ejecutá:

```matlab
run(fullfile('matlab', 'Respuesta_SerVo_Regulador.m'))
```

El script define la planta y los controladores, ejecuta la comparación lineal y genera las gráficas y la tabla de métricas. Usa los parámetros identificados del proyecto y se puede correr sin conectar un TCLab ni cargar el CSV del curso.

| Ruta | Contenido |
|---|---|
| `matlab/Respuesta_SerVo_Regulador.m` | Comparación principal de seguimiento, perturbación, esfuerzo de control y sensibilidad. |
| `matlab/controladores/` | Simulaciones individuales de los cuatro diseños. |
| `matlab/identificacion/` | Preparación de datos y comparación de modelos. Para repetir esta etapa se requiere un CSV compatible llamado `tclab_dyn_data1_75_25_55.csv`, con columnas `Time`, `H1` y `T1`, en la carpeta de identificación. La preparación de objetos `iddata` requiere System Identification Toolbox. |
| `figuras/` | Gráficas del estudio, diagrama del lazo y figura editable `sung.fig`. |

Las gráficas corresponden al trabajo original. Los datos experimentales suministrados para el curso se conservan fuera del repositorio. Esta publicación se centra en el diseño y la comparación simulada.
