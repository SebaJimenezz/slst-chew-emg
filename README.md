# SLST — código MATLAB para el análisis

Selección de scripts del estudio, editados para compartir su lógica sin distribuir datos. El directorio de trabajo original y los resultados no forman parte de esta carpeta. Los scripts conservan sus nombres para facilitar el cotejo con la procedencia de cada resultado.

## Entradas externas

En MATLAB, añade esta carpeta al path (incluidos los subdirectorios) y configura `SLST_WORK_ROOT` con la ruta de una **copia de trabajo externa** que contenga `Files/` y `final/`. El código usa la estructura original de subdirectorios para leer y escribir; no lo apuntes al archivo maestro si no quieres que modifique resultados locales. La carpeta del repositorio no se usa para datos ni resultados.

```matlab
addpath(genpath(pwd))  % Ejecutar desde la raíz del repositorio.
setenv('SLST_WORK_ROOT', '/ruta/al/directorio/de/trabajo')
```

Para las etapas que los necesitan, configura también estas variables con archivos autorizados que se mantengan fuera de Git:

- **`SLST_COHORT_FILE`**: CSV con `Stage,Subject,Group,AlternateChannels`. Solo debe contener las filas **incluidas** para cada etapa. Los valores de `Stage` son `bdf_import`, `bipolar`, `clean`, `onset`, `epochs`, `normalization`, `line_noise`, `tf` y `cop_segment`. La lista se aplica por etapa: no todas usaron exactamente los mismos archivos. `AlternateChannels` (0/1) activa la rama documentada en la importación y las derivaciones bipolares. `Group` debe ser `anesthesia` o `placebo` para `line_noise` y `cop_segment`; las otras etapas pueden dejar ese campo vacío. **Nunca inferir el grupo a partir del código de participante.**
- **`SLST_ELECTRODE_LOCATIONS`**: ruta externa al archivo de localización de canales utilizado por EEGLAB, solo para `extraer_semg_desde_bdf`. La importación requiere EEGLAB y BIOSIG. No incluye las reconstrucciones, uniones o correcciones de archivos individuales anteriores a los SET usados en el análisis.
- **`SLST_COP_DECISIONS_FILE`**: CSV con `Subject,Block,ExperimentalTrial,CoPIncluded,MappingMethod,MappingConfidence,ExclusionReason`. Para reconstruir la tabla canónica desde los inventarios, debe tener una fila por ensayo del protocolo, incluidos los no seleccionados; el orden se recupera con `ExperimentalTrial`. `CoPIncluded` es 0/1. El motivo de exclusión es obligatorio al excluir; método y confianza deben ser consistentes dentro del bloque. Si ya existe la máscara canónica autorizada y se empieza desde ella, no hace falta volver a generar esa tabla.

Las tablas originales de elipses CoP, insumos de comparación históricos, tablas de ensayo, señales y archivos de resultados que algunos scripts leen deben obtenerse por el procedimiento autorizado del estudio. No se deben reemplazar por una tabla vacía. Los scripts leen las claves de participante desde los insumos externos sin depender de su formato. El repositorio no contiene listados de participantes ni decisiones individuales de inclusión o exclusión. Los insumos y resultados pueden contener datos de participantes: **no subirlos junto al código**.

## Índice de análisis

| Etapa | Fuentes de referencia y orden |
| --- | --- |
| Preparación de sEMG y QC | En `EEG/pipeline_emg/Nov 2025/`: importación BDF regular → bipolar → limpieza → onset → bloques extendidos → normalización de épocas para amplitud/coactivación. `QC_lineNoise_suppFigure_v7` es un análisis de calidad de señal. Se incluyó la importación habitual como referencia metodológica, no como reproducción comprobada desde todos los BDF. |
| Segmentación de CoP | `EEG/final/01_codigo/preprocesamiento_cop/segmentar_cop_estudio.m` llama a `detectar_y_segmentar_SLST.m`. Lee CSV de plataforma con coordenadas `COPx` (y `COPy` para métricas posteriores) a 1.000 Hz. La revisión es interactiva; usar una carpeta externa nueva para evitar sobrescribir el archivo archivado. |
| Identidad y CoP | En `EEG/final/01_codigo/`: `build_canonical_trial_map` usa los inventarios y las decisiones externas; `PASO_01_crear_tabla_posturo_canonica` y su función auxiliar construyen las métricas. Los resultados finales de elipse vienen de las tablas originales. `IT1_POSTURO_01/02/03` hace la normalización, inferencia y los descriptivos en unidades originales. El inventario multimodal y la máscara están en `Proyecto/`. |
| Amplitud y coactivación | `PASO_EMG_01` → `PASO_EMG_02C`; `PASO_EMG_04` → `PASO_EMG_07`. De ambas ramas se alimentan `PASO_EMG_12B` y la figura v4. `PASO_EMG_09` es sensibilidad de modelos. |
| TF principal | `TF_Final_perTrial` → `PASO_EMG_TF_01/02/03`. A partir de la máscara del contraste: `PASO_EMG_TF_06` y `IT1_TF_12` para bandas/grupos; `PASO_EMG_TF_07` para métricas por ensayo. La figura usa interacción v5, mapas por grupo separados y bandas v5. |
| Asociaciones | sEMG–sway: `IT1_ASOC_02/03` y figura v6. TF–sway por ensayo: `IT1_ASOC_TF_01/02/09`. Para los cambios por participante, `IT1_ASOC_TF_03` aporta el emparejamiento; la versión logarítmica v2 produce el ajuste de la figura v7. La asociación TF–CCI se calcula en `PASO_INTEGRACION_04`. |
| Sensibilidad TF al inicio del apoyo | `IT2_TF_01` es auditoría de eventos; `IT2_TF_02_reconstruir_mapas('full')` reconstruye mapas de la cohorte con las entradas aprobadas. Pasar el archivo completo resultante a `IT2_TF_03_permutation_SLST_onset` y el resultado de la permutación a `IT2_TF_06_figura_estilo_anterior`. |

La carpeta contiene código fuente, no un paquete autónomo: el análisis estadístico utiliza Statistics and Machine Learning Toolbox; el procesamiento de señales utiliza Signal Processing Toolbox, secciones de TF necesitan Image Processing Toolbox y los pasos que leen archivos SET requieren EEGLAB. No se incluyen los toolboxes ni los archivos de entrada.

## Qué se comprobó del preprocesamiento

- **sEMG:** se comprobó la derivación bipolar a partir de los SET monopolares archivados en tres casos, incluidas las dos configuraciones de canales. Las señales bipolares coincidieron exactamente al comparar en la precisión de guardado. A partir de los SET bipolares se volvió a ejecutar la limpieza, la detección de onset, el recorte por bloques y la normalización. Se reprodujeron las 144 marcas de onset y la forma y los tiempos de 144 épocas normalizadas; la diferencia máxima de amplitud normalizada fue inferior a `4e-6`. Es una comprobación en una muestra, no una reproducción completa desde BDF de toda la cohorte.
- **CoP:** el detector propone cortes con una señal filtrada para detección (0.05–5 Hz y suavizado de 100 ms) y aplica un desplazamiento de 0.30 s en la rama automática. Conserva en los segmentos las coordenadas originales. El operador acepta/rechaza candidatos y puede añadir un inicio haciendo clic; estos cortes se marcan como manuales. El análisis emplea los primeros 3 s del segmento aceptado. El archivo de segmentos archivado, no una nueva sesión de revisión, es la entrada de referencia para reproducir el análisis original. Las decisiones por ensayo no se distribuyen.

## Convenciones que no deben cambiarse al reutilizar el código

- En CoP y sEMG, `B1`, `B2` y `B3` son las claves internas de Baseline, No-chew y Chew. Amplitud y coactivación usan las ventanas de 0–3 s y 0.2–3.2 s desde el onset, respectivamente.
- En el TF, la referencia de potencia es el intervalo preinstrucción de −1.0 a −0.4 s. No corresponde al bloque B1. El test principal está alineado a la instrucción; el análisis de sensibilidad usa el onset individual sin cambiar esa referencia de potencia.
- Los modelos TF–sway por ensayo y por participante no responden a la misma pregunta. La figura v7 de participantes usa los modelos proporcionales, no los resultados en cm² del script de emparejamiento.
