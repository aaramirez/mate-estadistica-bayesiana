# Estadística bayesiana

> La inferencia como actualización de creencias: previas, posteriores, decisión, intervalos creíbles, factores de Bayes, computación de la posterior, el modelo lineal bayesiano, modelos jerárquicos, el filtro de Kalman y las redes bayesianas.

Autor: Alexander A. Ramírez M.. Licencia: CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es). Sitio: https://aaramirez.github.io/mate-estadistica-bayesiana/

---

# Tabla de contenido

*Los 13 capítulos con sus secciones y sus laboratorios.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/temario.html.

El material de Matemática está en proceso de curado: puede tener errores.

## Parte 1 · Pensar con probabilidades

El teorema de Bayes convertido en método de inferencia, y la pregunta incómoda de dónde sale la previa.

### 01. De la verosimilitud a la posterior: la estadística clásica y la bayesiana

Previa, verosimilitud, posterior y predictiva: las cuatro piezas de toda inferencia bayesiana.

- Dos respuestas a qué es una probabilidad: frecuencia y grado de creencia
- El teorema de Bayes para densidades: la posterior es proporcional a previa por verosimilitud
- La verosimilitud como función del parámetro (la máxima verosimilitud está en Inferencia estadística)
- El principio de verosimilitud y por qué la regla de parada no cambia la posterior
- Intercambiabilidad y el teorema de representación de De Finetti
- La distribución predictiva: previa predictiva y posterior predictiva
- Actualización secuencial: la posterior de hoy es la previa de mañana

**Laboratorios**

- Lote a lote: agrega piezas buenas y defectuosas y mira cómo la posterior de la tasa de falla se angosta y se mueve
- Mismos datos, dos reglas de parada: compara el valor p de cada diseño con la posterior, que no cambia
- Bayes paso a paso en una malla: mira multiplicar previa por verosimilitud punto por punto y luego dividir por el área hasta que aparece la posterior
- La urna de Pólya: saca bolas con una semilla, mira la proporción estabilizarse en un valor distinto en cada corrida y el histograma de esos límites dibujar la previa beta de De Finetti
- Juego de predicción: antes de abrir el siguiente lote, apuesta con la posterior predictiva cuántas piezas fallarán y compara tu apuesta con el resultado

**Prácticas**

- En Python, evalúa en una malla la previa, la verosimilitud binomial y su producto normalizado con `numpy` y `scipy.stats`, y grafica las tres curvas. Qué observar: que la posterior queda entre la previa y la verosimilitud, más cerca de la que tiene más información

**La idea clave:** Posterior ∝ previa × verosimilitud: toda la inferencia bayesiana es esa proporcionalidad y su constante de normalización.

### 02. Familias conjugadas y la familia exponencial

Beta-binomial, gamma-Poisson y normal-normal: los casos en que la posterior se escribe con lápiz.

- Qué es una familia conjugada y por qué ahorra el cálculo
- Beta-binomial: la previa como pseudo-observaciones
- Gamma-Poisson y gamma-exponencial
- Normal con varianza conocida: la media posterior como promedio ponderado por precisiones
- Normal con media y varianza desconocidas: la normal-gamma inversa y la t de Student marginal
- Teorema: toda familia exponencial tiene una familia conjugada (demostración)
- Mezclas de conjugadas para previas con varias modas

**Laboratorios**

- Arrastra los parámetros a y b de la beta y los conteos observados: la posterior se recalcula y se lee como a + éxitos, b + fracasos
- Normal-normal: mueve la precisión de la previa y la de los datos y mira hacia dónde se inclina la media posterior
- Gamma-Poisson: llegan conteos de fallas día a día y mira la gamma posterior actualizarse sumando el conteo a α y uno a β
- Mezcla de dos betas como previa: mueve los pesos y los datos y mira cuál de las dos modas sobrevive en la posterior
- Calculadora de la normal-gamma inversa: introduce una muestra y sigue los pasos intermedios hasta la t de Student marginal de la media

**Prácticas**

- Con SymPy, multiplica una densidad gamma por la verosimilitud de Poisson y simplifica hasta reconocer otra gamma. Qué observar: qué parámetros cambian con los datos y cuáles solo con el tamaño de la muestra

**La idea clave:** Con una previa conjugada, actualizar es sumar: los datos se suman a los parámetros de la previa.

### 03. Elegir la previa: informativas, no informativas y de referencia

De dónde sale la previa, qué pasa cuando no se sabe nada y cuánto pesa la elección.

- Previas informativas: elicitar a un experto y traducirlo a parámetros
- La previa uniforme y su falta de invariancia ante reparametrizaciones
- La previa de Jeffreys: invariancia a partir de la información de Fisher (demostración)
- Previas impropias y cuándo la posterior sigue siendo propia
- Previas de referencia y previas débilmente informativas
- Análisis de sensibilidad: cuánto cambia la conclusión al cambiar la previa

**Laboratorios**

- Uniforme en p frente a uniforme en log-odds: transforma la previa y mira que deja de ser plana
- Sensibilidad: con pocos y con muchos datos, cambia la previa y mide cuánto se mueve la posterior
- Elicitación: da un valor típico y un rango plausible para la tasa de falla y mira la beta que traduce tu opinión, con sus cuantiles marcados
- Contraejemplo explorable: con una previa impropia, cambia el modelo y el número de datos y mira cuándo la posterior deja de tener área finita
- Previa débilmente informativa: compara una normal muy ancha y una moderada sobre un coeficiente logístico y mira la previa predictiva de las probabilidades amontonarse en 0 y 1 con la ancha

**Prácticas**

- En R o Python, calcula la previa de Jeffreys para la binomial y la Poisson a partir de la información de Fisher y compárala con la uniforme. Qué observar: la de la binomial es una beta(½, ½), que pesa más los extremos

**La idea clave:** La previa es parte del modelo: se declara, se justifica y se somete a un análisis de sensibilidad.

## Parte 2 · Inferir con la posterior

Estimar, dar intervalos y comparar modelos usando solo la distribución posterior.

### 04. Estimación paramétrica bayesiana y teoría de la decisión

El estimador de Bayes depende de la pérdida: media, mediana y moda son respuestas a preguntas distintas.

- Funciones de pérdida, riesgo frecuentista y riesgo de Bayes
- Teorema: la media posterior minimiza la pérdida cuadrática; la mediana, la absoluta; la moda, la 0-1 (demostración)
- El estimador MAP y su relación con la máxima verosimilitud penalizada
- Admisibilidad de los estimadores de Bayes
- El efecto de Stein y la contracción hacia una media común
- Propiedades asintóticas: consistencia de la posterior

**Laboratorios**

- Elige una pérdida (cuadrática, absoluta, asimétrica) y mira dónde cae el estimador óptimo sobre una posterior sesgada
- Contracción de James-Stein: varias medias a la vez, y el error total de estimarlas por separado frente a contraerlas
- Juego de predicción: sobre una posterior bimodal, adivina dónde caen la media, la mediana y la moda antes de mostrarlas
- MAP como mínimos cuadrados penalizados: mueve la varianza de la previa normal y mira el MAP seguir al estimador penalizado con el λ que le corresponde
- Consistencia: con una semilla fija, agrega datos y mira la posterior concentrarse en el valor verdadero; cambia la semilla y repite

**Prácticas**

- Simula en NumPy mil repeticiones de un experimento binomial y compara el error cuadrático medio de la proporción muestral y de la media posterior con previa beta(2, 2), para distintos valores verdaderos. Qué observar: en qué rango del parámetro gana cada estimador

**La idea clave:** El estimador bayesiano no es un número, es una decisión: cambia con la pérdida que se quiere evitar.

### 05. Intervalos creíbles y la asintótica de la posterior

Intervalos que se leen como se quisiera leer un intervalo de confianza, y cuándo coinciden con él.

- El intervalo creíble: probabilidad posterior del parámetro
- Intervalo de colas iguales e intervalo de máxima densidad (HPD)
- Comparación con el intervalo de confianza: qué afirma cada uno (los intervalos clásicos están en Inferencia estadística)
- La aproximación de Laplace: la posterior como normal alrededor de la moda
- El teorema de Bernstein-von Mises: con muchos datos, la previa se olvida
- Regiones creíbles en varias dimensiones

**Laboratorios**

- Sobre una posterior asimétrica, ajusta el intervalo de colas iguales y el HPD al mismo 95 % y compara sus longitudes
- Aumenta n y mira cómo la posterior se vuelve normal y su intervalo coincide con el de confianza
- Cobertura con repeticiones: simula cien experimentos con semilla y cuenta cuántos intervalos creíbles y de confianza contienen el valor verdadero, con n pequeño y grande
- Aproximación de Laplace: mueve los datos y compara la normal centrada en la moda con la posterior exacta, sobre todo en las colas
- Región creíble en dos dimensiones: mueve la correlación de una posterior bivariada y mira la elipse del 95 % frente al rectángulo de los dos intervalos marginales

**Prácticas**

- Calcula un HPD a partir de muestras de una gamma con una búsqueda del intervalo más corto en NumPy, y compáralo con los cuantiles 2,5 % y 97,5 %. Qué observar: cuánto más corto es el HPD cuanto más asimétrica es la posterior

**La idea clave:** Un intervalo creíble dice dónde está el parámetro con cierta probabilidad, dado lo observado.

### 06. Contraste bayesiano y selección de modelos

El factor de Bayes, la verosimilitud marginal y los criterios predictivos para elegir entre modelos.

- La verosimilitud marginal: cuánto predijo el modelo antes de ver los datos
- El factor de Bayes y las probabilidades posteriores de los modelos
- La navaja de Occam automática: por qué el factor de Bayes castiga la complejidad
- La paradoja de Lindley y la sensibilidad a previas difusas
- BIC como aproximación del factor de Bayes (deducción)
- Criterios predictivos: DIC, WAIC y validación cruzada dejando uno fuera (LOO)
- Comprobaciones predictivas posteriores: simular datos del modelo y compararlos con los reales
- Promediar modelos en lugar de elegir uno

**Laboratorios**

- Dos modelos para la misma muestra: mueve los datos y mira cómo cambia el factor de Bayes y la probabilidad de cada modelo
- La paradoja de Lindley: ensancha la previa de la alternativa y mira cómo el factor de Bayes favorece a la nula aunque el valor p sea pequeño
- Comprobación predictiva: compara histogramas de datos simulados por el modelo con los observados
- Navaja de Occam: compara un modelo rígido y uno flexible y mira cómo cada uno reparte su probabilidad entre todos los conjuntos de datos posibles
- LOO paso a paso: quita una observación a la vez y mira la densidad predictiva de cada punto y su k de Pareto señalar los influyentes

**Prácticas**

- Con ArviZ, calcula WAIC y LOO para dos regresiones ajustadas con PyMC sobre el mismo conjunto de datos. Qué observar: si ambos criterios ordenan igual los modelos y qué observaciones tienen un valor k de Pareto alto

**La idea clave:** Un modelo bueno es uno que predice bien datos que no ha visto, y la verosimilitud marginal mide exactamente eso.

## Parte 3 · Calcular la posterior

Cuando la posterior no tiene fórmula, se aproxima o se muestrea.

### 07. Computación bayesiana: Monte Carlo, muestreo de importancia y MCMC en la práctica

Integrar la posterior con muestras, y cómo saber si las muestras de una cadena sirven.

- La integral que no se puede hacer: la constante de normalización
- Monte Carlo directo y su error
- Muestreo de importancia: elegir la propuesta y vigilar los pesos
- MCMC aplicado a la posterior (Metropolis-Hastings y Gibbs se construyen en Simulación)
- Diagnósticos de convergencia: trazas, R-hat y tamaño efectivo de muestra
- Más allá del paseo aleatorio: muestreadores de Langevin, Monte Carlo hamiltoniano y NUTS
- Lenguajes de programación probabilística: Stan y PyMC
- Inferencia variacional como alternativa rápida

**Laboratorios**

- Muestreo de importancia: mueve la propuesta sobre la posterior y mira cómo el tamaño efectivo de muestra cae cuando las colas no la cubren
- Cuatro cadenas desde puntos distintos: mira las trazas mezclarse y el R-hat bajar hacia 1
- Paseo aleatorio frente a Monte Carlo hamiltoniano sobre una posterior en forma de banana
- Monte Carlo directo: aumenta el número de muestras con varias semillas y mira el error de la estimación caer como 1/√n
- Inferencia variacional: ajusta una normal a una posterior asimétrica y mira cuánto se quedan cortas sus colas frente a las muestras de MCMC

**Prácticas**

- Ajusta en PyMC el modelo beta-binomial del curso y compara la posterior muestreada con la exacta del capítulo 2. Qué observar: el R-hat, el tamaño efectivo de muestra y la diferencia entre ambos histogramas

**La idea clave:** La posterior se conoce por sus muestras, y una muestra solo vale si las cadenas convergieron.

## Parte 4 · Modelos bayesianos

La regresión y sus extensiones vistas como modelos probabilísticos completos.

### 08. El modelo lineal gaussiano: del planteamiento clásico al bayesiano

La regresión con previas conjugadas, una y varias variables explicativas, y la predicción.

- El punto de partida clásico: mínimos cuadrados, pruebas t y F y predicción (desarrollado en Modelos lineales)
- Una variable explicativa con previa normal-gamma conjugada
- Varias variables explicativas: la posterior de los coeficientes y de la varianza
- La previa g de Zellner
- Predicción bayesiana: la predictiva posterior es una t de Student
- Selección y validación del modelo por simulación y remuestreo

**Laboratorios**

- Agrega puntos a una nube y mira la banda de rectas muestreadas de la posterior y la banda predictiva
- Mueve g en la previa de Zellner y mira los coeficientes ir de cero a mínimos cuadrados
- La previa como datos ficticios: mira la previa conjugada dibujada como puntos extra en la nube y cómo tiran de la recta al cambiar su peso
- Calculadora paso a paso: la precisión de la previa y X'X se suman, y cada matriz intermedia se muestra hasta llegar a la media posterior de los coeficientes
- Lado a lado: mínimos cuadrados y posterior con previa informativa para n = 5 y para n = 500

**Prácticas**

- Ajusta la misma regresión con `statsmodels` y con PyMC usando previas vagas. Qué observar: que las medias posteriores coinciden con los estimadores de mínimos cuadrados y en qué se diferencian los intervalos

**La idea clave:** Con previas conjugadas, la regresión bayesiana es mínimos cuadrados con datos ficticios añadidos por la previa.

### 09. El modelo lineal con otras previas y con residuos no esféricos

Regularización como previa, previas de selección de variables y errores heterocedásticos o correlacionados.

- Previas no conjugadas y el muestreador de Gibbs por bloques
- Ridge y lasso como estimadores MAP con previa normal y de Laplace
- Previas de selección: *spike and slab* y herradura
- Errores con colas pesadas: la t de Student como mezcla de normales
- Heterocedasticidad: modelar la varianza
- Errores autocorrelacionados AR(1) en la regresión bayesiana

**Laboratorios**

- Compara las previas normal, Laplace y herradura sobre los mismos coeficientes y mira cuáles se van a cero
- Agrega un dato atípico y compara la recta con errores normales y con errores t
- Gibbs por bloques animado: alterna la actualización de los coeficientes y de la varianza y mira la cadena avanzar en escalera
- Heterocedasticidad: haz crecer la varianza con x y compara la banda predictiva con varianza constante y con varianza modelada
- Errores AR(1): mueve ρ y compara la posterior de la pendiente cuando se modela la autocorrelación y cuando se ignora

**Prácticas**

- En PyMC, ajusta una regresión con errores t de Student a datos con atípicos generados por ti. Qué observar: cómo la posterior de los grados de libertad detecta las colas pesadas

**La idea clave:** Cada técnica de regularización es una previa, y cada supuesto sobre el error es una verosimilitud que se puede cambiar.

### 10. Regresión no lineal y modelos lineales generalizados bayesianos

Cuando la posterior no es conjugada: la verosimilitud no lineal y su muestreo.

- La función de verosimilitud de un modelo no lineal
- Por qué aquí no hay fórmula cerrada y hace falta MCMC
- Regresión logística y de Poisson bayesianas
- Identificabilidad y posteriores con crestas
- Reparametrizar para que el muestreador funcione

**Laboratorios**

- Curva de crecimiento logístico: mira la nube de curvas posteriores y cómo se ensancha donde no hay datos
- Una posterior con cresta: cambia la parametrización y mira cómo mejora la mezcla de la cadena
- Superficie de verosimilitud: mueve los dos parámetros de una curva exponencial y mira el punto recorrer un mapa de calor sin fórmula cerrada para su máximo
- Regresión de Poisson: arrastra los conteos observados y mira la tasa posterior y su banda en la escala del conteo
- Contraejemplo de separación perfecta: en una logística, mueve un punto hasta separar las clases y mira la posterior del coeficiente desbocarse hasta que la previa la contiene

**Prácticas**

- Ajusta con brms en R (o con Bambi en Python) una regresión logística y grafica la probabilidad predicha con su banda creíble. Qué observar: dónde es más ancha la banda y por qué

**La idea clave:** Si se puede escribir la verosimilitud, se puede hacer inferencia bayesiana: el cálculo lo pone el muestreador.

### 11. Modelos jerárquicos y Bayes empírico

Varios grupos que comparten información: entre no agrupar nada y agruparlo todo.

- Tres opciones: un modelo por grupo, un solo modelo o un modelo jerárquico
- Hiperparámetros e hiperprevias
- Contracción parcial: los grupos pequeños se acercan a la media común
- El ejemplo clásico de las ocho escuelas
- Parametrización centrada y no centrada
- Bayes empírico: estimar la previa con los datos

**Laboratorios**

- Tasas de falla en veinte fábricas: mueve la varianza entre fábricas y mira cada estimación deslizarse hacia la media común
- El embudo de Neal: compara cómo muestrean la parametrización centrada y la no centrada
- Tres opciones lado a lado: sin agrupar, todo agrupado y jerárquico, con el error de cada una frente a tasas verdaderas simuladas con semilla
- Bayes empírico frente a jerárquico completo: compara los intervalos de cada fábrica y mira cuánta incertidumbre se pierde al fijar la previa con los datos
- Juego de predicción: una fábrica con solo tres piezas probadas; apuesta cuánto se moverá su estimación hacia la media común y compruébalo

**Prácticas**

- Ajusta en PyMC o Stan el modelo de las ocho escuelas en sus dos parametrizaciones. Qué observar: las divergencias que reporta el muestreador en la centrada y su ausencia en la otra

**La idea clave:** Un modelo jerárquico deja que los datos decidan cuánto se parecen los grupos entre sí.

## Parte 5 · Dinámica y grafos

La inferencia bayesiana en el tiempo y en redes de variables.

### 12. Modelos de espacio de estados y el filtro de Kalman

Actualizar la creencia sobre un estado oculto cada vez que llega una observación, y estimar modelos dinámicos con eso.

- Ecuación de estado y ecuación de observación
- El filtro de Kalman como regla de Bayes recursiva para normales (deducción)
- Predicción, corrección y la ganancia de Kalman
- La verosimilitud por descomposición del error de predicción
- Suavizado de Rauch-Tung-Striebel
- Estimación bayesiana de modelos macroeconómicos de equilibrio general: previas y posteriores de sus parámetros
- Comparar modelos dinámicos con la verosimilitud marginal frente a un VAR (el VAR está en Econometría)

**Laboratorios**

- Sigue a un objeto con observaciones ruidosas: mueve el ruido del proceso y el de la medición y mira la ganancia de Kalman y la banda de incertidumbre
- Filtrado frente a suavizado sobre la misma serie
- Kalman paso a paso: en cada instante, la campana de la predicción (previa), la de la observación (verosimilitud) y la corregida (posterior), con la ganancia entre ellas
- Verosimilitud por error de predicción: mueve la varianza del ruido y mira la log-verosimilitud dibujar su curva y su máximo
- Datos faltantes: borra observaciones de la serie y mira la banda del estado abrirse en el hueco y cerrarse al volver los datos

**Prácticas**

- Programa el filtro de Kalman de un nivel local en NumPy y compáralo con `statsmodels.tsa.UnobservedComponents`. Qué observar: que las estimaciones del estado y la log-verosimilitud coinciden

**La idea clave:** Filtrar es aplicar Bayes en cada paso: la predicción es la previa y la observación la corrige.

### 13. Redes bayesianas: modelo probabilístico y aprendizaje

Grafos dirigidos que factorizan una distribución conjunta, y cómo se aprenden sus parámetros y su estructura.

- Factorizar una conjunta con un grafo dirigido acíclico
- Independencia condicional y d-separación
- Inferencia exacta: eliminación de variables
- Aprender los parámetros con previas de Dirichlet
- Aprender la estructura: puntajes bayesianos y búsqueda
- Redes bayesianas y causalidad: lo que el grafo permite y lo que no

**Laboratorios**

- Red de diagnóstico: fija la evidencia en un nodo y mira propagarse las probabilidades por la red
- d-separación: elige dos nodos y un conjunto condicionante y comprueba si quedan independientes
- Eliminación de variables animada: elige el orden de eliminación y mira el tamaño de los factores intermedios crecer o mantenerse
- Aprender una tabla con Dirichlet: agrega casos a una probabilidad condicional y mira los conteos mezclarse con los de la previa
- Explicar por la otra causa: observa el efecto común de dos causas y mira cómo confirmar una baja la probabilidad de la otra

**Prácticas**

- Con `pgmpy` en Python, define una red de cinco nodos, simula datos de ella y aprende la estructura con un puntaje BDeu. Qué observar: cuántos datos hacen falta para recuperar los arcos originales

**La idea clave:** Un grafo dirigido convierte una distribución enorme en un producto de distribuciones pequeñas y locales.
