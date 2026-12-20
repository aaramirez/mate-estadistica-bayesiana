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

---

# De la verosimilitud a la posterior: la estadística clásica y la bayesiana

*La fábrica de celdas de litio ya sabía, por experiencia, que alrededor del 3 % de sus celdas sale defectuosa. Después probó seis lotes de 50 y encontró 12 defectuosas en 300. La estadística clásica responde con un intervalo de confianza que no usa la experiencia; la bayesiana junta las dos cosas en una sola distribución para la tasa de falla, Beta(15, 385), con media 0,0375 y una probabilidad de 0,78 de que la tasa pase del 3 %. Este capítulo arma esa maquinaria: qué es una probabilidad, el teorema de Bayes para densidades, la verosimilitud, por qué la regla de parada no importa, el teorema de De Finetti con la urna de Pólya, la predictiva y la actualización lote a lote.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html.

El material de Matemática está en proceso de curado: puede tener errores.

Este curso trata el parámetro de un modelo como algo incierto y describe esa incertidumbre con una distribución de probabilidad. Se apoya en tres cursos anteriores: [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/) (la verosimilitud, la máxima verosimilitud, los intervalos y los contrastes clásicos), [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html) (Monte Carlo y la construcción de los algoritmos de **Monte Carlo por cadenas de Markov**, MCMC por *Markov chain Monte Carlo*) y [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/). Lo que ya está allí se nombra y se enlaza; aquí se usa.

**Observación 1.1** (La fábrica). Celdas Ejemplo es la misma fábrica ficticia de celdas de ion de litio del curso de Inferencia estadística, ahora con su red de veinte plantas. Allí, con 7 celdas defectuosas en un lote de 200, el intervalo de Clopper-Pearson del 95 % para la proporción de defectuosas fue (0,0142; 0,0708) ([Inferencia, cap. 6](https://aaramirez.github.io/mate-inferencia/06-intervalos-de-confianza.html)). Aquí la misma pregunta se responde con Bayes. Los datos son ficticios y salen de `celdas.py` con semilla 2026; la práctica de este capítulo lo escribe. El conjunto `lotes` tiene seis lotes de 50 celdas con **2, 1, 3, 1, 2 y 3** defectuosas: los cuatro primeros son las 7 en 200 de Inferencia, y en total son **12 de 300**. La experiencia de la fábrica dice «3 %, con el peso de 100 celdas»: esa es la previa $\text{Beta}(3,97)$, con media 0,03 y el 95 % de su probabilidad entre 0,0063 y 0,0711.

## Dos respuestas a qué es una probabilidad: frecuencia y grado de creencia

> **Imagínalo así.** Un pronóstico dice «70 % de lluvia mañana». Mañana pasa una sola vez: o llueve o no. El 70 % no puede ser la frecuencia de lluvias en infinitas repeticiones de mañana, que no existen. Es una medida de cuánto apuesta el meteorólogo, calibrada con la experiencia: de todos los días en que dijo 70 %, llovió en unos siete de cada diez. Las dos lecturas de la probabilidad conviven en esa frase.

**Definición 1.2** (probabilidad como frecuencia y como creencia). En la lectura **frecuentista** (*frequentist*), la probabilidad de un suceso es el límite de su frecuencia relativa en repeticiones independientes del mismo experimento; los parámetros, como la tasa de falla $p$, son constantes desconocidas y no tienen distribución. En la lectura **bayesiana** o **subjetiva** (*Bayesian, subjective*), la probabilidad es el **grado de creencia** (*degree of belief*) de un observador, sujeto a los axiomas de Kolmogórov; cualquier cantidad desconocida, también un parámetro, puede tener una distribución que describe lo que se sabe de ella.

Las dos lecturas usan los mismos axiomas y las mismas reglas de cálculo ([Probabilidad, cap. 4](https://aaramirez.github.io/mate-probabilidad/04-probabilidad-condicional.html)). Lo que cambia es **a qué se le pone probabilidad**. Para el frecuentista, «la probabilidad de que $p>0{,}03$» no tiene sentido: $p$ es un número fijo y es mayor que 0,03 o no lo es. Lo que sí puede preguntar es qué tan raro sería observar 12 defectuosas en 300 si $p$ fuera 0,03; eso es un valor p, una probabilidad sobre los datos. Para el bayesiano, la pregunta sobre $p$ es la natural, y su respuesta es una probabilidad posterior.

Thomas Bayes la usó así en un ensayo publicado en 1763, después de su muerte; Pierre-Simon Laplace la redescubrió en 1774 y la aplicó, entre otras cosas, a la proporción de nacimientos de varones en París. Bruno de Finetti y Frank Ramsey le dieron en el siglo XX la base subjetiva, y Leonard Savage la unió a la teoría de la decisión en 1954.

*Diagrama: **Dos preguntas distintas sobre la misma fábrica.** A la izquierda, la lectura de frecuencia: $p$ fijo, veinte inspecciones imaginarias de 300 celdas con $p=0{,}03$ y la pregunta qué tan raro sería ver 12. A la derecha, la de creencia: la posterior Beta(15, 385) con el área a la derecha de 0,03 sombreada, $P(p>0{,}03\mid y)=0{,}7775$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-1))

## El teorema de Bayes para densidades: la posterior es proporcional a previa por verosimilitud

Bayes para sucesos dice $P(A\mid B)=P(B\mid A)P(A)/P(B)$. La inferencia necesita la versión para un parámetro continuo $\theta$ y datos $y$, que pueden ser discretos (conteos de defectuosas) o continuos (horas de autonomía).

**Definición 1.3** (previa, verosimilitud, evidencia y posterior). Un **modelo bayesiano** da dos densidades (respecto de la medida de Lebesgue o de la de contar). La **previa** (*prior*) $\pi(\theta)$ describe lo que se sabe de $\theta$ antes de ver los datos. El **modelo de los datos** $p(y\mid\theta)$ es la densidad de $y$ para cada $\theta$; vista como función de $\theta$ con $y$ fijo se llama **verosimilitud** (*likelihood*), $L(\theta;y)$. La **evidencia** o **verosimilitud marginal** (*marginal likelihood*) es $m(y)=\int p(y\mid\theta)\pi(\theta)\,d\theta$, y la **posterior** (*posterior*) $\pi(\theta\mid y)$ es la densidad condicional de $\theta$ dado $y$.

**Teorema 1.4** (Bayes para densidades). Si $(\theta,Y)$ tiene densidad conjunta $f(\theta,y)=p(y\mid\theta)\,\pi(\theta)$ y $0<m(y)<\infty$, la densidad condicional de $\theta$ dado $Y=y$ es

$$
\pi(\theta\mid y)=\frac{p(y\mid\theta)\,\pi(\theta)}{m(y)}\ \propto\ \pi(\theta)\,L(\theta;y).\tag{1.1}
$$

**Demostración · [Teorema 1.4](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-bayes).** La idea: la condicional es la conjunta dividida por la marginal, y la marginal de $Y$ es la integral de la conjunta en $\theta$.

Por el teorema de Tonelli, como $f\ge 0$, la marginal de $Y$ es $m(y)=\int f(\theta,y)\,d\theta$. Para los $y$ con $0<m(y)<\infty$, la función $g(\theta)=f(\theta,y)/m(y)$ es no negativa e integra 1 en $\theta$: es una densidad. Falta ver que es la condicional, es decir, que para conjuntos medibles $A$ y $B$ se cumple $P(\theta\in A,\,Y\in B)=\int_B\bigl(\int_A g\,d\theta\bigr)m(y)\,dy$. El lado derecho es $\int_B\int_A f(\theta,y)\,d\theta\,dy$, porque $g\,m=f$ donde $m>0$, y el conjunto $\{m=0\}$ tiene probabilidad cero para $Y$. Por Tonelli otra vez, eso es $\iint_{A\times B}f$, que es el lado izquierdo. La constante $m(y)$ no depende de $\theta$, de donde sale la proporcionalidad. $\blacksquare$

∎

La consecuencia práctica es enorme: para obtener la posterior basta multiplicar dos funciones de $\theta$ y reconocer el resultado, o dividir por su área. Todo lo demás del curso es elegir la previa, calcular esa área cuando no hay fórmula y usar la posterior para decidir.

**Ejemplo 1.5** (la tasa de falla con la previa de la fábrica). Con 12 defectuosas en 300, $L(p;y)=\binom{300}{12}p^{12}(1-p)^{288}$. La previa es $\pi(p)\propto p^{2}(1-p)^{96}$. Su producto es $p^{14}(1-p)^{384}$, el núcleo de una $\text{Beta}(15,385)$: esa es la posterior, sin integrar nada. Su media es $15/400=0{,}0375$, su moda $14/398=0{,}0352$ y $P(p>0{,}03\mid y)=0{,}7775$. La media queda entre la previa (0,03) y la proporción observada (0,04): $0{,}0375=0{,}25\cdot0{,}03+0{,}75\cdot0{,}04$, con pesos 100/400 y 300/400, las celdas que «aporta» cada fuente. El [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) generaliza la cuenta.

*Diagrama: **Previa × verosimilitud ∝ posterior.** Tres paneles con la misma escala: la previa Beta(3, 97), la verosimilitud de 12 en 300 con máximo en 0,04 y la posterior Beta(15, 385), más angosta que las dos y entre ellas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-2))

*Diagrama: **El flujo de trabajo bayesiano.** Modelo, previa y comprobación predictiva previa; datos, posterior, diagnóstico del cálculo, comprobación predictiva posterior y decisión. Las flechas punteadas vuelven a la previa o al modelo cuando una comprobación falla.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-3))

> **Laboratorio interactivo: Bayes paso a paso en una malla: mira multiplicar previa por verosimilitud punto por punto y luego dividir por el área hasta que aparece la posterior**
>
> La malla pone la previa en unos pocos puntos. «2. × verosimilitud» multiplica cada barra por $L(p;y)$; «Punto por punto» lo hace barra por barra. «3. ÷ área» divide por la suma de Δ por las alturas y superpone la posterior exacta. La lectura compara el área con la evidencia exacta $m(y)$ y la media de la malla con la exacta. Baja la malla a 6 puntos: ¿cuánto se equivoca? Cambia la previa a la uniforme y mira mover la posterior.
>
> La malla cubre de 0 al valor donde termina la posterior; cada punto es el centro de un intervalo de ancho Δ. El área es la suma de Δ por la altura de cada barra.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-3

### Práctica (en la terminal): Prepara la carpeta del curso y calcula la posterior en una malla

Vas a crear la carpeta de prácticas del curso, `estadistica-bayesiana`, con su entorno virtual y el programa de los datos de la fábrica, y a calcular la posterior de la tasa de falla en una malla de 1501 puntos. Necesitas Python 3.10 o más reciente. Estos comandos crean la carpeta, que usan todas las prácticas, e instalan NumPy, SciPy, pandas, Matplotlib, SymPy, statsmodels, PyMC y ArviZ.

```
# Windows
mkdir $HOME\estadistica-bayesiana
cd $HOME\estadistica-bayesiana
python -m venv .venv
.venv\Scripts\activate
pip install numpy scipy pandas matplotlib sympy statsmodels pymc arviz

# macOS y Linux
mkdir -p ~/estadistica-bayesiana
cd ~/estadistica-bayesiana
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pandas matplotlib sympy statsmodels pymc arviz
```

1. Guarda este programa como `celdas.py` dentro de `estadistica-bayesiana`. Genera los datos de todo el curso; los demás capítulos lo importan con `from celdas import cargar`.

```
"""Los datos de Celdas Ejemplo del curso «Estadística bayesiana».

Celdas Ejemplo es la fábrica ficticia de celdas de ion de litio del curso «Inferencia
estadística»; aquí vuelve con su red de veinte plantas. Datos ficticios, generados con
NumPy y semilla 2026 (cada conjunto empieza su propio generador con esa semilla, así no
depende del orden en que se llamen). Los que vienen de Inferencia (autonomía y fallas
por día) se copian tal cual de ese curso.

Uso:
    python celdas.py              # escribe los CSV en la carpeta actual
    from celdas import cargar     # cargar("lotes") devuelve un DataFrame

Conjuntos (nombre → capítulos donde se usa):
    lotes        6 lotes de 50 celdas y sus defectuosas (caps. 1 a 7)
    fallas       fallas por día en la línea, 60 días, en el orden en que llegaron (caps. 2 y 6)
    autonomia    autonomía de una carga de 20 baterías, horas (caps. 2, 3 y 5)
    plantas      celdas probadas y defectuosas en las 20 plantas (caps. 4 y 11)
    regresion    autonomía contra temperatura y ciclos de 30 baterías (caps. 8 y 9)
    banco        falla o no de 60 celdas en el banco según la temperatura (cap. 10)
    degradacion  capacidad perdida (%) según los ciclos de carga (cap. 10)
    resistencia  resistencia interna medida día a día, 60 días (cap. 12)
    red          tablas de la red de diagnóstico de una celda (cap. 13; ver RED)
"""
from pathlib import Path

import numpy as np
import pandas as pd

SEMILLA = 2026

# Las tablas de probabilidad de la red de diagnóstico (cap. 13).
# Calor: la celda trabajó a alta temperatura. Defecto: defecto de fabricación.
# Degradación (hijos de Calor y Defecto). Autonomía baja e Hinchazón (hijos de Degradación).
RED = {
    "Calor": {"si": 0.20},
    "Defecto": {"si": 0.05},
    "Degradacion": {("no", "no"): 0.02, ("no", "si"): 0.60,
                    ("si", "no"): 0.30, ("si", "si"): 0.90},  # P(Deg = sí | Calor, Defecto)
    "Autonomia_baja": {"no": 0.10, "si": 0.80},  # P(Autonomía baja = sí | Degradación)
    "Hinchazon": {"no": 0.01, "si": 0.40},       # P(Hinchazón = sí | Degradación)
}

def _rng():
    return np.random.default_rng(SEMILLA)

def lotes():
    """Seis lotes de 50 celdas. Los cuatro primeros son las 7 defectuosas en 200 de Inferencia."""
    defectuosas = [2, 1, 3, 1, 2, 3]
    return pd.DataFrame({"lote": range(1, 7), "celdas": 50, "defectuosas": defectuosas})

def fallas():
    """Las 60 fallas por día de Inferencia (suma 127), en un orden de llegada fijo."""
    frec = {0: 8, 1: 17, 2: 14, 3: 11, 4: 4, 5: 4, 6: 1, 7: 1}
    conteos = np.repeat(list(frec), list(frec.values()))
    orden = _rng().permutation(conteos)
    return pd.DataFrame({"dia": range(1, 61), "fallas": orden})

def autonomia():
    """La autonomía de una carga de 20 baterías (horas), la misma de Inferencia."""
    x = [12.10, 11.92, 11.28, 10.06, 13.09, 11.57, 11.82, 11.21, 11.48, 11.06,
         11.93, 12.10, 11.77, 12.54, 10.71, 12.82, 11.10, 11.63, 11.19, 11.52]
    return pd.DataFrame({"bateria": range(1, 21), "horas": x})

def plantas():
    """Veinte plantas: tasa verdadera logit-normal alrededor de 4 %, muestras muy desiguales."""
    rng = _rng()
    n = np.array([3, 8, 12, 20, 25, 30, 40, 50, 60, 75,
                  90, 100, 120, 150, 180, 200, 250, 300, 400, 500])
    rng.shuffle(n)
    logit = np.log(0.04 / 0.96) + rng.normal(0, 0.5, 20)
    p = 1 / (1 + np.exp(-logit))
    y = rng.binomial(n, p)
    return pd.DataFrame({"planta": range(1, 21), "celdas": n, "defectuosas": y,
                         "tasa_verdadera": p.round(4)})

def regresion():
    """30 baterías: autonomía (h) = 13,2 − 0,045·temperatura − 0,18·ciclos (cientos) + N(0; 0,45²)."""
    rng = _rng()
    temp = rng.uniform(10, 45, 30).round(1)
    ciclos = rng.uniform(0, 8, 30).round(1)
    horas = 13.2 - 0.045 * temp - 0.18 * ciclos + rng.normal(0, 0.45, 30)
    return pd.DataFrame({"bateria": range(1, 31), "temperatura": temp, "ciclos": ciclos,
                         "horas": horas.round(2)})

def banco():
    """60 celdas en el banco a 30–70 °C; P(falla) = logística(−10 + 0,18·T)."""
    rng = _rng()
    temp = np.repeat(np.arange(30, 71, 4), [6, 5, 6, 5, 6, 5, 6, 5, 6, 5, 5])
    p = 1 / (1 + np.exp(-(-10 + 0.18 * temp)))
    falla = rng.binomial(1, p)
    return pd.DataFrame({"celda": range(1, 61), "temperatura": temp, "falla": falla})

def degradacion():
    """Capacidad perdida (%) a los 0, 100, …, 1500 ciclos: 25/(1 + e^{−(c−800)/180}) + N(0; 0,8²), sin bajar de 0."""
    rng = _rng()
    c = np.arange(0, 1501, 100)
    y = 25 / (1 + np.exp(-(c - 800) / 180)) + rng.normal(0, 0.8, c.size)
    return pd.DataFrame({"ciclos": c, "perdida": np.clip(y, 0, None).round(2)})

def resistencia():
    """Nivel local: μ_t = μ_{t−1} + N(0; 0,3²), y_t = μ_t + N(0; 1²), μ_0 = 20 mΩ, 60 días."""
    rng = _rng()
    mu = 20 + np.cumsum(rng.normal(0, 0.3, 60))
    y = mu + rng.normal(0, 1.0, 60)
    return pd.DataFrame({"dia": range(1, 61), "medida": y.round(2), "nivel_verdadero": mu.round(3)})

def red():
    """Las tablas de la red como DataFrame largo (variable, padres, P(sí | padres))."""
    filas = [("Calor", "", RED["Calor"]["si"]), ("Defecto", "", RED["Defecto"]["si"])]
    for (c, d), p in RED["Degradacion"].items():
        filas.append(("Degradacion", f"Calor={c}, Defecto={d}", p))
    for g, p in RED["Autonomia_baja"].items():
        filas.append(("Autonomia_baja", f"Degradacion={g}", p))
    for g, p in RED["Hinchazon"].items():
        filas.append(("Hinchazon", f"Degradacion={g}", p))
    return pd.DataFrame(filas, columns=["variable", "padres", "p_si"])

CONJUNTOS = {f.__name__: f for f in [lotes, fallas, autonomia, plantas, regresion, banco,
                                      degradacion, resistencia, red]}

def cargar(nombre):
    """Devuelve el conjunto como DataFrame (lo genera; no hace falta el CSV)."""
    return CONJUNTOS[nombre]()

def guardar(carpeta="."):
    carpeta = Path(carpeta)
    for nombre, f in CONJUNTOS.items():
        f().to_csv(carpeta / f"{nombre}.csv", index=False)
    print(f"{len(CONJUNTOS)} archivos CSV en {carpeta.resolve()}")

if __name__ == "__main__":
    guardar()
```

2. Córrelo una vez para escribir los nueve archivos CSV (*comma-separated values*, valores separados por comas):

```
python celdas.py
```

3. Guarda este programa como `malla_posterior.py` en la misma carpeta.

```
"""Bayes en una malla: previa Beta(3, 97), los seis lotes de la fábrica (12 de 300) y la posterior.

Uso: python malla_posterior.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from celdas import cargar

d = cargar("lotes")
print(d)
y, n = int(d["defectuosas"].sum()), int(d["celdas"].sum())
print(f"total: {y} defectuosas en {n} celdas")

p = np.linspace(0, 0.15, 1501)                  # la malla de valores de p
dp = p[1] - p[0]
previa = stats.beta.pdf(p, 3, 97)                # «3 %, con el peso de 100 celdas»
verosim = stats.binom.pmf(y, n, p)               # L(p; y) evaluada en cada punto
producto = previa * verosim
area = np.trapezoid(producto, dx=dp)             # aproxima m(y), la evidencia
posterior = producto / area

media = np.trapezoid(p * posterior, dx=dp)
print(f"área de previa x verosimilitud: {area:.6f}")
print(f"posterior en la malla: media {media:.4f}, máximo en p = {p[np.argmax(posterior)]:.4f}")
exacta = stats.beta(3 + y, 97 + n - y)
print(f"exacta Beta({3 + y}, {97 + n - y}): media {exacta.mean():.4f}, moda {(2 + y) / (98 + n):.4f}")
print(f"mayor diferencia entre la malla y la exacta: {np.max(np.abs(posterior - exacta.pdf(p))):.2e}")
print(f"proporción observada {y / n:.4f}, media previa {3 / 100:.4f}")

plt.plot(p, previa, color="tab:orange", label="previa Beta(3, 97)")
plt.plot(p, verosim / np.trapezoid(verosim, dx=dp), color="tab:blue", ls="--", label="verosimilitud (área 1)")
plt.plot(p, posterior, color="tab:green", lw=2.5, label="posterior")
plt.xlabel("tasa de falla p")
plt.ylabel("densidad")
plt.legend()
plt.title("La posterior queda entre la previa y la verosimilitud")
plt.savefig("malla_posterior.png", dpi=120)
plt.show()
```

4. Ejecútalo:

```
python malla_posterior.py
```

**Qué observar:** el programa imprime los seis lotes y «12 defectuosas en 300 celdas». El área de previa por verosimilitud es $0{,}045967$, la evidencia $m(y)$. La posterior de la malla tiene media $0{,}0375$ y máximo en $0{,}0352$, las mismas cifras de la $\text{Beta}(15,385)$ exacta, y la mayor diferencia entre las dos densidades es del orden de $10^{-12}$. En la gráfica, la posterior queda entre la previa (media 0,03) y la verosimilitud (máximo en 0,04), más cerca de la verosimilitud, que trae 300 celdas contra las 100 de la previa, y es más angosta que las dos. Si usas NumPy anterior a la versión 2.0, cambia `np.trapezoid` por `np.trapz`.

## La verosimilitud como función del parámetro

La verosimilitud ya apareció en Inferencia, donde su máximo da el estimador de máxima verosimilitud ([Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html)). Aquí importa leerla de otra manera: **los datos quedan fijos y lo que varía es el parámetro**. $L(p;y)$ dice qué tan bien predijo cada valor de $p$ lo que de hecho pasó.

**Observación 1.6** (la verosimilitud no es una densidad del parámetro). Para la binomial, $\int_0^1\binom{n}{y}p^y(1-p)^{n-y}\,dp=\binom ny B(y+1,n-y+1)=\frac{n!}{y!\,(n-y)!}\cdot\frac{y!\,(n-y)!}{(n+1)!}=\frac1{n+1}$. Con $n=300$, el área bajo $L$ es $1/301$, no 1. Y si se reparametriza, por ejemplo con $\phi=\log\frac{p}{1-p}$, la verosimilitud en $\phi$ se obtiene sustituyendo, sin el jacobiano que sí lleva una densidad. Además, $L$ se define salvo una constante que no dependa de $\theta$: multiplicarla por 5 no cambia ninguna conclusión. Por eso se usa la **verosimilitud relativa** $L(\theta;y)/L(\hat\theta;y)$, que vale 1 en el máximo.

Con 12 de 300 el máximo está en $\hat p=0{,}04$. La verosimilitud relativa en $p=0{,}03$ es $0{,}6264$: los datos son un 63 % tan verosímiles con la tasa nominal como con la mejor. Eso no es una probabilidad de que $p=0{,}03$; para hablar de probabilidades sobre $p$ hace falta la previa.

*Diagrama: **La verosimilitud de 12 en 300.** La curva $L(p)/L(0{,}04)$, con máximo en 0,04 y valor 0,6264 en 0,03. Un recuadro recuerda que su área es 1/301: no es una densidad de $p$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-4))

## El principio de verosimilitud y por qué la regla de parada no cambia la posterior

Como la posterior solo usa los datos a través de $L(\theta;y)$, y $L$ se define salvo una constante, dos experimentos cuyas verosimilitudes son proporcionales dan la misma posterior. Esa observación tiene nombre.

**Definición 1.7** (principio de verosimilitud). El **principio de verosimilitud** (*likelihood principle*) dice que toda la evidencia que un experimento aporta sobre $\theta$ está en su función de verosimilitud: si dos experimentos con el mismo parámetro dan resultados $y_1$ y $y_2$ con $L_1(\theta;y_1)=c\,L_2(\theta;y_2)$ para todo $\theta$, con $c>0$ que no depende de $\theta$, las conclusiones sobre $\theta$ deben ser las mismas.

**Teorema 1.8** (la posterior cumple el principio de verosimilitud). Si $L_1(\theta;y_1)=c\,L_2(\theta;y_2)$ para todo $\theta$ y las dos evidencias son finitas y positivas, con la misma previa $\pi$ se obtiene la misma posterior: $\pi(\theta\mid y_1)=\pi(\theta\mid y_2)$.

**Demostración · [Teorema 1.8](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pv-post).** Por [(1.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-bayes), $\pi(\theta\mid y_1)=\pi(\theta)L_1(\theta;y_1)/\int\pi L_1$. Sustituyendo $L_1=cL_2$ en el numerador y en el denominador, $c$ sale de la integral y se cancela: queda $\pi(\theta)L_2(\theta;y_2)/\int\pi L_2=\pi(\theta\mid y_2)$. $\blacksquare$

∎

**Ejemplo 1.9** (dos inspectores, los mismos datos). El inspector A decidió probar **60 celdas** y encontró 3 defectuosas: su modelo es binomial, $P(Y=3)=\binom{60}{3}p^3(1-p)^{57}$. El inspector B decidió probar **hasta encontrar la 3.ª defectuosa** y le tomó 60 celdas: su modelo es binomial negativo, $P(N=60)=\binom{59}{2}p^3(1-p)^{57}$, porque la celda 60 es defectuosa y entre las 59 anteriores hay 2. Las verosimilitudes difieren en la constante $\binom{60}3/\binom{59}2=34\,220/1711=20$.

Los dos contrastan $H_0:p=0{,}10$ contra $p<0{,}10$ ([Inferencia, cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html)). Para A, lo extremo es encontrar pocas defectuosas: el valor p es $P(Y\le3)=0{,}1374$. Para B, lo extremo es tardar mucho en llegar a la tercera: $P(N\ge60)=P(\text{a lo sumo 2 en las primeras 59})=0{,}0573$. Al 10 %, B rechaza y A no. Con previa uniforme, los dos obtienen la misma posterior $\text{Beta}(4,58)$, con media 0,0645 y $P(p<0{,}10\mid y)=0{,}8710$.

La diferencia está en que el valor p suma probabilidades de resultados **que no ocurrieron**, y cuáles son esos depende de lo que el inspector habría hecho. La posterior solo mira el resultado observado. Allan Birnbaum mostró en 1962 que el principio de verosimilitud se sigue de otros dos que casi todo estadístico acepta, el de suficiencia y el de condicionalidad; el argumento sigue discutido, pero la consecuencia para la práctica es clara: en el análisis bayesiano se puede mirar los datos a medida que llegan y parar cuando se quiera, sin corregir la posterior. Eso no vuelve inocua cualquier regla: parar cuando los datos «se ven bien» sí cambia las propiedades frecuentistas de la decisión, y el [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html) compara las dos coberturas.

*Diagrama: **Dos reglas de parada, una posterior.** Dos filas de 60 celdas con las defectuosas en las posiciones 17, 38 y 60. Arriba, A con su valor p binomial 0,1374; abajo, B con su valor p binomial negativo 0,0573. Debajo, la única posterior Beta(4, 58), con $P(p<0{,}10)=0{,}8710$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-5))

> **Laboratorio interactivo: Mismos datos, dos reglas de parada: compara el valor p de cada diseño con la posterior, que no cambia**
>
> Mueve el número de celdas probadas, las defectuosas y el valor de la nula. La gráfica dibuja la posterior, la misma para los dos inspectores, con el área a la izquierda de $p_0$; las barras dan el valor p de cada diseño con la línea del 5 %. La lectura muestra las dos constantes de la verosimilitud y su cociente $n/k$. Busca datos en que un inspector rechace al 5 % y el otro no.
>
> Inspector A probó n celdas fijas y encontró k defectuosas (binomial). Inspector B probó hasta encontrar la k-ésima defectuosa y le tomó n celdas (binomial negativa). Los datos son los mismos; la verosimilitud solo cambia en una constante.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-2

## Intercambiabilidad y el teorema de representación de De Finetti

¿De dónde sale la idea de que hay un $p$ «verdadero» si la probabilidad es un grado de creencia? De Finetti respondió que no hace falta suponerlo: basta una simetría en lo que se cree sobre las celdas.

**Definición 1.10** (intercambiabilidad). Las variables $y_1,\dots,y_n$ son **intercambiables** (*exchangeable*) si su distribución conjunta no cambia al permutarlas: $P(y_1,\dots,y_n)=P(y_{\sigma(1)},\dots,y_{\sigma(n)})$ para toda permutación $\sigma$. Una sucesión infinita es intercambiable si lo son todos sus tramos finitos.

Las celdas de un lote son intercambiables si lo que se cree de «defectuosa, buena, buena» es lo mismo que de «buena, buena, defectuosa»: solo importa cuántas. Las variables independientes e idénticamente distribuidas son intercambiables, pero no al revés: en el [Proposición 1.12](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-polya) de abajo, ver una defectuosa sube la probabilidad de que la siguiente también lo sea.

**Teorema 1.11** (De Finetti; versión de Hewitt y Savage). Si $y_1,y_2,\dots$ es una sucesión infinita intercambiable de variables con valores 0 y 1, existe una única medida de probabilidad $Q$ en $[0,1]$ tal que, para todo $n$ y todo $y_1,\dots,y_n$ con $k=\sum y_i$,

$$
P(y_1,\dots,y_n)=\int_0^1p^{k}(1-p)^{n-k}\,dQ(p).\tag{1.2}
$$

Además, la proporción $\frac1n\sum_{i\le n}y_i$ converge casi seguramente a una variable con distribución $Q$.

No se demuestra aquí: Bruno de Finetti lo probó para variables binarias en 1931 y Edwin Hewitt y Leonard Savage lo extendieron a espacios generales en 1955. La idea de la demostración: los primeros $n$ valores de un tramo de $N$ intercambiables se comportan como extracciones sin reposición de una urna que contiene los $N$ valores del tramo; al hacer $N\to\infty$, sacar sin reposición se parece cada vez más a sacar con reposición, y la composición de la urna se vuelve la $p$ de la mezcla. El teorema dice que **creer en la intercambiabilidad es lo mismo que creer en un modelo binomial con una previa** $Q$: la tasa $p$ aparece como el límite de la proporción observada, y la previa, como la creencia sobre ese límite.

**Proposición 1.12** (la urna de Pólya es una mezcla beta-Bernoulli). Una urna tiene $a>0$ bolas defectuosas y $b>0$ buenas. En cada paso se saca una al azar, se anota su color $y_i$ (1 si es defectuosa), se devuelve y se agrega otra del mismo color. Para cualquier sucesión $y_1,\dots,y_n$ con $k$ unos,

$$
P(y_1,\dots,y_n)=\frac{B(a+k,\;b+n-k)}{B(a,b)}=\int_0^1p^k(1-p)^{n-k}\,\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}\,dp.\tag{1.3}
$$

Las sacadas son intercambiables, la medida de De Finetti es $\text{Beta}(a,b)$ y la proporción de defectuosas en la urna converge a una variable $\text{Beta}(a,b)$.

**Demostración · [Proposición 1.12](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-polya).** La idea: el numerador de cada paso solo depende de cuántas bolas de ese color ya salieron, no de cuándo.

Antes del paso $j$ hay $a+b+j-1$ bolas, así que los denominadores dan $(a+b)(a+b+1)\cdots(a+b+n-1)$. Cuando sale la $i$-ésima defectuosa, sin importar en qué paso, hay $a+i-1$ defectuosas, y cuando sale la $i$-ésima buena hay $b+i-1$ buenas. El producto de los numeradores es $a(a+1)\cdots(a+k-1)\cdot b(b+1)\cdots(b+n-k-1)$, que solo depende de $k$: las sacadas son intercambiables. Con $a(a+1)\cdots(a+k-1)=\Gamma(a+k)/\Gamma(a)$,

$$
P(y_1,\dots,y_n)=\frac{\Gamma(a+k)\,\Gamma(b+n-k)}{\Gamma(a)\,\Gamma(b)}\cdot\frac{\Gamma(a+b)}{\Gamma(a+b+n)}=\frac{B(a+k,b+n-k)}{B(a,b)}.
$$

La integral de la derecha de [(1.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-polya) es $B(a+k,b+n-k)/B(a,b)$ por la definición de la función beta, así que la igualdad vale. La sucesión infinita de sacadas es intercambiable, y por la unicidad en el [Teorema 1.11](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-finetti) su medida $Q$ es $\text{Beta}(a,b)$. La proporción en la urna después de $n$ sacadas es $(a+k)/(a+b+n)$, que tiene el mismo límite que $k/n$; por el teorema, ese límite tiene distribución $\text{Beta}(a,b)$. $\blacksquare$

∎

La intercambiabilidad finita no alcanza. Una urna con una bola defectuosa y una buena, de la que se sacan las dos **sin** reposición, da $P(1,0)=P(0,1)=\tfrac12$ y $P(1,1)=P(0,0)=0$: es intercambiable. Si fuera una mezcla como [(1.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-finetti), $\int p^2\,dQ=0$ obligaría a $Q$ a estar en $p=0$ y $\int(1-p)^2\,dQ=0$ a estar en $p=1$, lo que es imposible. Esa sucesión no se puede extender a una infinita intercambiable.

*Diagrama: **La urna de Pólya.** Una urna con 2 defectuosas y 3 buenas; tres sacadas con la bola agregada marcada y la proporción de cada paso: 0,400, 0,500, 0,429 y 0,500. Abajo, la regla: tras $k$ defectuosas en $n$ sacadas, la próxima es defectuosa con probabilidad $(2+k)/(5+n)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-6))

*Diagrama: **De Finetti como experimento en dos etapas.** Primero se sortea $p$ de la previa, una sola vez; después las celdas salen independientes con probabilidad $p$. Quien no conoce $p$ ve una sucesión intercambiable que no es independiente.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-7))

> **Laboratorio interactivo: La urna de Pólya: saca bolas con una semilla, mira la proporción estabilizarse en un valor distinto en cada corrida y el histograma de esos límites dibujar la previa beta de De Finetti**
>
> Elige cuántas bolas defectuosas y buenas tiene la urna al inicio y cuántas sacadas hace cada corrida. «Una corrida» dibuja el camino de la proporción; «Mil corridas» junta las proporciones finales en un histograma, por tandas, con la densidad $\text{Beta}(a,b)$ encima. La lectura compara la media y la desviación de los límites con las de la beta. Prueba $a=b=1$: los límites se reparten parejo entre 0 y 1.
>
> En cada sacada se mira el color de una bola al azar, se devuelve y se agrega otra del mismo color. La urna «aprende» de sus propias sacadas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-4

## La distribución predictiva: previa predictiva y posterior predictiva

La fábrica no solo quiere saber $p$: quiere saber cuántas celdas defectuosas traerá el próximo lote. Eso es una predicción de un dato, no de un parámetro.

**Definición 1.13** (previa predictiva y posterior predictiva). La **previa predictiva** (*prior predictive*) de un dato $\tilde y$ es $m(\tilde y)=\int p(\tilde y\mid\theta)\pi(\theta)\,d\theta$: lo que el modelo espera ver antes de los datos. La **posterior predictiva** (*posterior predictive*) es la distribución de $\tilde y$ dados los datos observados, $p(\tilde y\mid y)$.

**Proposición 1.14** (la predictiva promedia el modelo con la posterior). Si $\tilde y$ y $y$ son condicionalmente independientes dado $\theta$,

$$
p(\tilde y\mid y)=\int p(\tilde y\mid\theta)\,\pi(\theta\mid y)\,d\theta.\tag{1.4}
$$

**Demostración · [Proposición 1.14](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pred-post).** La densidad conjunta de $(\tilde y,\theta)$ dado $y$ es $p(\tilde y,\theta\mid y)=p(\tilde y\mid\theta,y)\,\pi(\theta\mid y)$, por la definición de densidad condicional aplicada dentro de la ley condicionada a $y$. La independencia condicional da $p(\tilde y\mid\theta,y)=p(\tilde y\mid\theta)$. Integrando en $\theta$ se obtiene la marginal de $\tilde y$ dado $y$, que es [(1.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-predictiva). $\blacksquare$

∎

Para la binomial con posterior $\text{Beta}(a,b)$, la predictiva de $\tilde y$ defectuosas en $m$ celdas es la **beta-binomial** (*beta-binomial*): $P(\tilde y=k\mid y)=\binom mk B(a+k,b+m-k)/B(a,b)$, la misma cuenta de [(1.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-polya) multiplicada por las $\binom mk$ maneras de ordenar.

**Ejemplo 1.15** (el lote 7). Con la posterior $\text{Beta}(15,385)$, la predictiva para un lote de 50 da $P(0)=0{,}165$, $P(1)=0{,}285$, $P(2)=0{,}258$, $P(3)=0{,}163$, $P(4)=0{,}080$, $P(5)=0{,}032$, $P(6)=0{,}011$ y $P(7)=0{,}003$, con media $50\cdot15/400=1{,}875$. Si se fijara $p$ en su media, la binomial con $p=0{,}0375$ daría $P(0)=0{,}148$ y varianza $1{,}805$; la predictiva tiene varianza $2{,}025$, porque suma la incertidumbre sobre $p$. Antes de cualquier lote, la previa predictiva con $\text{Beta}(3,97)$ era más ancha: $P(0)=0{,}290$, $P(1)=0{,}298$, $P(2)=0{,}202$, $P(3)=0{,}112$, $P(4)=0{,}055$ y $P(5)=0{,}025$.

La previa predictiva sirve para revisar la previa: si con ella el modelo espera lotes con 20 defectuosas de 50, la previa dice algo que nadie cree. El [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html) la usa así, y la posterior predictiva, para comparar el modelo con los datos, es del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

*Diagrama: **Previa predictiva y posterior predictiva de un lote de 50.** Barras claras con Beta(3, 97) y oscuras con Beta(15, 385), con sus probabilidades. Los puntos, la binomial con $p$ fija en 0,0375, más angosta.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-8))

> **Laboratorio interactivo: Juego de predicción: antes de abrir el siguiente lote, apuesta con la posterior predictiva cuántas piezas fallarán y compara tu apuesta con el resultado**
>
> Apuesta cuántas defectuosas traerá el próximo lote de 50 (con el deslizador o tocando la gráfica) y pulsa «Abrir el lote». Se muestran la predictiva, el resultado y la probabilidad que la predictiva le daba a tu apuesta. «Siguiente lote» actualiza la posterior con lo que salió. Los lotes 1 a 6 son los de la fábrica; desde el 7, se simulan con la semilla. El marcador compara tus aciertos con los de apostar siempre la moda.
>
> También puedes apostar con un clic o un toque sobre la gráfica. Los lotes 1 a 6 son los de la fábrica; desde el 7 se simulan con la semilla de la lectura: primero se sortea p de la posterior actual y después las 50 celdas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-5

## Actualización secuencial: la posterior de hoy es la previa de mañana

La fábrica no recibe los 300 resultados de una vez: los recibe lote a lote. ¿Da lo mismo actualizar seis veces que una?

**Teorema 1.16** (actualización secuencial). Si $y_1$ y $y_2$ son condicionalmente independientes dado $\theta$,

$$
\pi(\theta\mid y_1,y_2)=\frac{p(y_2\mid\theta)\,\pi(\theta\mid y_1)}{p(y_2\mid y_1)}.\tag{1.5}
$$

Es decir: la posterior tras $y_1$ hace de previa para $y_2$, y el resultado es la posterior con los dos datos juntos. En particular, el orden en que llegan no importa.

**Demostración · [Teorema 1.16](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-secuencial).** Por [(1.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-bayes) con los dos datos y la independencia condicional, $\pi(\theta\mid y_1,y_2)=p(y_1\mid\theta)\,p(y_2\mid\theta)\,\pi(\theta)/m(y_1,y_2)$. Por [(1.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-bayes) con $y_1$, $p(y_1\mid\theta)\pi(\theta)=m(y_1)\,\pi(\theta\mid y_1)$. Sustituyendo, $\pi(\theta\mid y_1,y_2)=p(y_2\mid\theta)\,\pi(\theta\mid y_1)\cdot m(y_1)/m(y_1,y_2)$. Como $m(y_1,y_2)=m(y_1)\,p(y_2\mid y_1)$ por la definición de densidad condicional, la constante es $1/p(y_2\mid y_1)$. Por la [Proposición 1.14](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pred-post), $p(y_2\mid y_1)=\int p(y_2\mid\theta)\pi(\theta\mid y_1)\,d\theta$, que es justo el área del numerador. El caso de $n$ datos sale por inducción, y la expresión con todos juntos es simétrica en el orden. $\blacksquare$

∎

**Ejemplo 1.17** (los seis lotes, uno por uno). Con la previa $\text{Beta}(3,97)$ y cada lote sumando sus defectuosas al primer parámetro y sus buenas al segundo: lote 1 (2 de 50), $\text{Beta}(5,145)$, media 0,0333; lote 2 (1), $\text{Beta}(6,194)$, 0,0300; lote 3 (3), $\text{Beta}(9,241)$, 0,0360; lote 4 (1), $\text{Beta}(10,290)$, 0,0333; lote 5 (2), $\text{Beta}(12,338)$, 0,0343; lote 6 (3), $\text{Beta}(15,385)$, 0,0375. Tras el lote 4, que completa las 7 en 200 de Inferencia, el intervalo central del 95 % es (0,0162; 0,0564), comparable con el de Clopper-Pearson (0,0142; 0,0708) pero más angosto, porque suma las 100 celdas de la experiencia. El ancho del intervalo baja de 0,0648 con la previa a 0,0370 tras el lote 6.

Este es el modo en que trabaja un sistema que aprende en línea: no guarda los datos viejos, guarda la posterior. Con previas conjugadas, como aquí, esa posterior son dos números. La evidencia de todos los datos resulta ser el producto de las predictivas de cada lote dado los anteriores, $m(y_1,\dots,y_n)=\prod_ip(y_i\mid y_{1:i-1})$, y el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) usa esa identidad para comparar modelos.

*Diagrama: **La cadena de lotes.** De Beta(3, 97) a Beta(15, 385) en seis pasos, cada uno con las defectuosas del lote y la media resultante; abajo, la misma posterior de una sola vez.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-9))

*Diagrama: **La posterior se angosta.** La previa y las seis posteriores superpuestas, y el ancho del intervalo del 95 % lote a lote: 6,5; 5,6; 4,7; 4,6; 4,0; 3,8 y 3,7 puntos porcentuales.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-diagrama-10))

> **Laboratorio interactivo: Lote a lote: agrega piezas buenas y defectuosas y mira cómo la posterior de la tasa de falla se angosta y se mueve**
>
> Agrega celdas una por una o lotes completos. «Siguiente lote de la fábrica» carga los seis lotes reales en orden y llega a Beta(15, 385); «Lote simulado de 50» sortea un lote con la $p$ verdadera del deslizador y la semilla de la lectura, y marca esa $p$ con una línea discontinua. Las posteriores anteriores quedan en trazo tenue. Cambia la previa a la uniforme o a la de Jeffreys y mira cuánto pesa con pocos datos y cuánto con 300.
>
> Cada celda buena suma 1 a b y cada defectuosa suma 1 a a. «Siguiente lote de la fábrica» agrega los lotes reales en su orden (2, 1, 3, 1, 2 y 3 defectuosas de 50). Los lotes simulados usan la semilla de la lectura.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#01-lab-1

> **En la práctica.** **Dónde vive Bayes hoy.** Las plataformas de pruebas A/B de productos digitales informan «la probabilidad de que la variante B sea mejor», una probabilidad posterior con previas beta sobre las tasas de conversión, y permiten mirar los resultados cada día sin la corrección que exigiría un valor p. Los filtros de correo no deseado bayesianos, popularizados por el ensayo «A Plan for Spam» de Paul Graham en 2002, combinan la evidencia de cada palabra con una probabilidad previa. En confiabilidad y mantenimiento predictivo, las tasas de falla de un componente se estiman con una previa armada con el historial del fabricante y se actualizan con cada lote, como en este capítulo. Para modelos sin fórmula, PyMC y Stan calculan la posterior con muestras ([cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)); `scipy.stats.beta` y `scipy.stats.betabinom` bastan para los casos conjugados.

## Ejercicios

**Ejercicio 1.1** ★☆☆. Con la previa uniforme $\text{Beta}(1,1)$, ¿cuál es la posterior de $p$ después de los lotes 1 a 3 (6 defectuosas en 150)? Da su media.

**Pista.** Multiplica $p^0(1-p)^0$ por $p^6(1-p)^{144}$ y reconoce el núcleo.

**Solución.** $\text{Beta}(7,145)$, con media $7/152=0{,}0461$. Con la previa de la fábrica sería $\text{Beta}(9,241)$, media 0,0360: la experiencia tira hacia el 3 %.

**Ejercicio 1.2** ★☆☆. Con la previa $\text{Beta}(3,97)$, calcula la probabilidad previa predictiva de que un lote de 50 no tenga ninguna defectuosa.

**Pista.** $P(0)=B(3,97+50)/B(3,97)$; escribe las funciones beta con factoriales o con la función gamma.

**Solución.** $B(3,147)/B(3,97)=\frac{\Gamma(147)\,\Gamma(100)}{\Gamma(150)\,\Gamma(97)}=\frac{99\cdot98\cdot97}{149\cdot148\cdot147}=\frac{941\,094}{3\,241\,644}=0{,}290$.

**Ejercicio 1.3** ★★☆. En la urna de Pólya con $a=2$ y $b=3$, calcula la probabilidad de que las dos primeras sacadas sean defectuosas de dos maneras: paso a paso y con [(1.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-polya). ¿Es mayor o menor que $(2/5)^2$? ¿Qué dice eso de la independencia?

**Pista.** Paso a paso: $\frac25\cdot\frac36$. Con la fórmula, $B(4,3)/B(2,3)$.

**Solución.** $\frac25\cdot\frac36=\frac15$. Con la fórmula, $B(4,3)=\frac{3!\,2!}{6!}=\frac1{60}$ y $B(2,3)=\frac{1!\,2!}{4!}=\frac1{12}$, cociente $\frac{12}{60}=\frac15$. Es mayor que $\frac4{25}$: ver una defectuosa sube la probabilidad de la siguiente, $P(y_2=1\mid y_1=1)=\frac12>\frac25$. Las sacadas son intercambiables pero no independientes.

**Ejercicio 1.4** ★★☆. Demuestra que si $y_1,\dots,y_n$ es una mezcla como [(1.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#eq:bay01-finetti), entonces $\text{Cov}(y_1,y_2)=\text{Var}_Q(p)\ge0$. ¿Cuánto vale para la urna de Pólya con $a=2$, $b=3$?

**Pista.** $E(y_1y_2)=\int p^2\,dQ$ y $E(y_1)=\int p\,dQ$.

**Solución.** $\text{Cov}(y_1,y_2)=\int p^2\,dQ-(\int p\,dQ)^2=\text{Var}_Q(p)$. Con $Q=\text{Beta}(2,3)$, $\text{Var}=\frac{2\cdot3}{5^2\cdot6}=0{,}04$; comprobación: $P(1,1)-(2/5)^2=0{,}2-0{,}16=0{,}04$.

**Ejercicio 1.5** ★★☆. Antes de abrir el lote 6, la posterior era $\text{Beta}(12,338)$. Calcula la probabilidad predictiva de que el lote 6 traiga exactamente 3 defectuosas.

**Pista.** Beta-binomial con $m=50$, $k=3$: $\binom{50}3B(15,385)/B(12,338)$. Usa `scipy.stats.betabinom(50, 12, 338).pmf(3)`.

**Solución.** $0{,}146$. La moda de esa predictiva es 1, con $P(1)=0{,}304$: el lote 6 trajo algo más de lo más probable, y por eso la media posterior subió de 0,0343 a 0,0375.

**Ejercicio 1.6** ★★★. Un tercer inspector usa una regla de parada cualquiera que solo depende de lo ya observado: por ejemplo, parar si la proporción pasa de 5 % después de 30 celdas o al llegar a 200. Demuestra que, si termina con $k$ defectuosas en $n$ celdas, su verosimilitud es proporcional a $p^k(1-p)^{n-k}$, y que su posterior es la misma de los otros dos.

**Pista.** La probabilidad de la sucesión observada $y_1,\dots,y_n$ es el producto de las probabilidades de cada celda por la indicadora de que la regla no paró antes de $n$ y paró en $n$. Esa indicadora es función de los datos, no de $p$.

**Solución.** $P(y_1,\dots,y_n,\ N=n)=\prod_ip^{y_i}(1-p)^{1-y_i}\cdot\mathbf 1\{\text{la regla para en }n\text{ con }y_1,\dots,y_n\}=p^k(1-p)^{n-k}\cdot c(y)$, con $c(y)\in\{0,1\}$ que no depende de $p$ y vale 1 para la sucesión que se observó. Por el [Teorema 1.8](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html#bay01-pv-post), con la misma previa la posterior es $\pi(p)\,p^k(1-p)^{n-k}$ normalizada.

**Ejercicio 1.7** ★★★. Demuestra con la varianza total que la predictiva de $\tilde y$ defectuosas en $m$ celdas cumple $\text{Var}(\tilde y\mid y)=m\,E[p(1-p)\mid y]+m^2\,\text{Var}(p\mid y)$, y calcula los dos sumandos para el lote 7 con $\text{Beta}(15,385)$.

**Pista.** Condiciona en $p$: $E(\tilde y\mid p)=mp$ y $\text{Var}(\tilde y\mid p)=mp(1-p)$. Para la beta, $\text{Var}(p)=\frac{ab}{(a+b)^2(a+b+1)}$.

**Solución.** $\text{Var}(\tilde y\mid y)=E[\text{Var}(\tilde y\mid p)]+\text{Var}[E(\tilde y\mid p)]=m\,E[p(1-p)]+m^2\text{Var}(p)$. Con $\text{Var}(p)=\frac{15\cdot385}{400^2\cdot401}=9{,}0\cdot10^{-5}$ y $E[p(1-p)]=0{,}0375-(9{,}0\cdot10^{-5}+0{,}0375^2)=0{,}0360$: el primer sumando es $1{,}800$ y el segundo $0{,}225$, total $2{,}025$. La binomial con $p$ fija solo tiene algo parecido al primero ($1{,}805$).

## Con la IA

### Prompt para la IA: ¿Frecuentista o bayesiano?

```
Te voy a describir una pregunta de mi trabajo que quiero responder con datos (por ejemplo, si una tasa de falla subió o si un cambio mejoró una métrica). Ayúdame a escribirla de las dos maneras: como contraste con valor p y como probabilidad posterior. Dime qué previa razonable usaría, qué datos necesito y qué diría cada respuesta con palabras que entienda mi jefe.
```

### Prompt para la IA: Revisa mi demostración de la urna de Pólya

```
Te voy a pasar mi demostración de que la urna de Pólya con a defectuosas y b buenas da sucesiones intercambiables con probabilidad B(a + k, b + n − k)/B(a, b). Revisa el argumento de los numeradores, el paso a la función gamma y la conclusión sobre la medida de De Finetti. Señala el primer error sin darme la demostración completa.
```

## La idea clave

Una probabilidad puede describir lo que se sabe, y entonces también el parámetro tiene distribución. El teorema de Bayes para densidades dice cómo cambia: la posterior es la previa por la verosimilitud, dividida por la evidencia. Como solo entra la verosimilitud, y ella se define salvo una constante, la regla de parada no cambia la posterior, aunque sí el valor p. De Finetti muestra que creer en la intercambiabilidad equivale a creer en un modelo con una previa, y la urna de Pólya lo hace visible. La predictiva promedia el modelo con la posterior para anticipar el próximo lote, y la actualización secuencial convierte la posterior de hoy en la previa de mañana: la fábrica pasó de Beta(3, 97) a Beta(15, 385) en seis lotes. **Posterior ∝ previa × verosimilitud: toda la inferencia bayesiana es esa proporcionalidad y su constante de normalización.**

## Pruébate

### Pruébate

- **¿Por qué para un frecuentista no tiene sentido «la probabilidad de que $p>0{,}03$»?**
  Respuesta: Porque $p$ es una constante desconocida, no un resultado repetible; solo los datos tienen distribución.
- **¿Qué cambia en la posterior si se multiplica la verosimilitud por 7?**
  Respuesta: Nada: la constante sale de la integral de la evidencia y se cancela.
- **¿Por qué el valor p depende de la regla de parada y la posterior no?**
  Respuesta: El valor p suma probabilidades de resultados no observados, que dependen del diseño; la posterior solo usa la verosimilitud del resultado observado.
- **¿Las variables intercambiables son independientes?**
  Respuesta: No necesariamente: en la urna de Pólya, ver una defectuosa sube la probabilidad de la siguiente.
- **¿Por qué la predictiva del lote 7 es más ancha que la binomial con $p$ fija?**
  Respuesta: Porque además de la variación binomial incluye la incertidumbre sobre $p$.
- **¿Importa el orden en que llegan los lotes?**
  Respuesta: No: la posterior final es la misma, Beta(15, 385), en cualquier orden.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es un «libro holandés» (*Dutch book*) y por qué obliga a que los grados de creencia cumplan los axiomas de la probabilidad?
   Pista: busca «Dutch book argument de Finetti coherence».
2. ¿Cuál es el argumento de Birnbaum de 1962 y por qué Deborah Mayo lo discutió en 2014?
   Pista: busca «Birnbaum likelihood principle Mayo 2014 Statistical Science».
3. ¿Qué es el problema de mirar los datos muchas veces (*optional stopping*) en las pruebas A/B y cómo lo tratan las plataformas que usan valores p?
   Pista: busca «peeking problem A/B testing sequential testing».
4. ¿Qué es una martingala y cómo prueba que la proporción de la urna de Pólya converge?
   Pista: busca «Pólya urn martingale convergence».
5. ¿Qué dice el teorema de Cox sobre las reglas que debe cumplir un razonamiento plausible?
   Pista: busca «Cox's theorem plausible reasoning Jaynes».

## Para saber más

### Para saber más

- [Bayes' theorem](https://en.wikipedia.org/wiki/Bayes%27_theorem) · el teorema, su historia y sus formas, en inglés
- [Likelihood principle](https://en.wikipedia.org/wiki/Likelihood_principle) · el principio de verosimilitud y el ejemplo de la regla de parada, en inglés
- [De Finetti's theorem](https://en.wikipedia.org/wiki/De_Finetti%27s_theorem) · el teorema de representación y sus extensiones, en inglés
- [Pólya urn model](https://en.wikipedia.org/wiki/P%C3%B3lya_urn_model) · la urna y su relación con la beta-binomial, en inglés
- [Posterior predictive distribution](https://en.wikipedia.org/wiki/Posterior_predictive_distribution) · la previa y la posterior predictivas, en inglés
- [Bayesian Data Analysis](https://sites.stat.columbia.edu/gelman/book/) · el libro de Gelman y otros, con su versión en PDF gratuita, en inglés
- [scipy.stats.betabinom](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.betabinom.html) · la beta-binomial en SciPy, en inglés

---

# Familias conjugadas y la familia exponencial

*Con la previa Beta(3, 97) y 12 celdas defectuosas en 300, la posterior es Beta(15, 385): bastó sumar las defectuosas a 3 y las buenas a 97. Con las fallas por día pasa lo mismo: la previa Gamma(5, 2) más 127 fallas en 60 días da Gamma(132, 62). Y con la autonomía de 20 baterías, la normal de la previa y la de los datos se combinan pesadas por su precisión. Este capítulo explica por qué en esos casos actualizar es sumar: define las familias conjugadas, demuestra los pares beta-binomial, gamma-Poisson, gamma-exponencial, normal-normal y normal-gamma inversa con su t de Student marginal, prueba que toda familia exponencial tiene una conjugada y muestra cómo las mezclas de conjugadas representan creencias con varias modas.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) obtuvo la posterior de la tasa de falla multiplicando dos funciones y reconociendo el resultado. Este capítulo estudia cuándo eso es posible siempre, para cualquier dato, y qué hay detrás: la familia exponencial, que ya apareció en Inferencia a propósito de la suficiencia.

**Observación 2.1** (La fábrica). Los datos son los de Celdas Ejemplo, la fábrica ficticia del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), y salen de `celdas.py` con semilla 2026. Se usan tres conjuntos: `lotes` (12 defectuosas en 300 celdas), `fallas` (las fallas por día de la línea durante 60 días, 127 en total, con media 2,1167; los diez primeros días traen 4, 1, 1, 3, 1, 0, 3, 0, 2 y 5) y `autonomia` (las horas que dura una carga en 20 baterías, con media 11,645 y desviación 0,7068). Los dos últimos son los mismos que el curso de Inferencia analizó con intervalos clásicos.

## Qué es una familia conjugada y por qué ahorra el cálculo

> **Imagínalo así.** Un contador que lleva la caja de una tienda no guarda cada recibo: guarda el saldo. Cada recibo nuevo se suma al saldo y el recibo se archiva. Con una previa conjugada pasa lo mismo: lo que se sabe de la tasa de falla cabe en dos números, y cada lote nuevo se suma a esos dos números.

**Definición 2.2** (familia conjugada). Una familia $\mathcal F$ de distribuciones para $\theta$ es **conjugada** (*conjugate*) del modelo $p(y\mid\theta)$ si, para toda previa $\pi\in\mathcal F$ y todo dato $y$ con evidencia finita y positiva, la posterior $\pi(\theta\mid y)$ también está en $\mathcal F$. Si $\mathcal F$ está indexada por pocos números, los **hiperparámetros** (*hyperparameters*), actualizar es pasar de unos hiperparámetros a otros.

La beta es conjugada de la binomial: eso fue el ejemplo de la fábrica en el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html). En cambio, una previa normal sobre $p$ no lo es: $\exp\{-(p-\mu)^2/(2s^2)\}\,p^{12}(1-p)^{288}$ no es el núcleo de ninguna normal, porque su logaritmo no es un polinomio de grado 2 en $p$. Tampoco sirve el extremo opuesto: la familia de *todas* las distribuciones es conjugada de cualquier modelo, pero no ahorra nada. Lo valioso es una familia **chica**, con un número fijo de hiperparámetros.

¿Qué se ahorra? Tres integrales. La posterior sale sin integrar. La evidencia $m(y)$, que el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) necesita para comparar modelos, sale como un cociente de constantes de normalización. Y la predictiva del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) también tiene fórmula. Sin conjugación, esas tres cosas se calculan con una malla, en una o dos dimensiones, o con muestras ([cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)).

*Diagrama: **Los pares conjugados del capítulo.** Para cada verosimilitud, su parámetro, la previa, la posterior y la predictiva: binomial y beta; Poisson y gamma; exponencial y gamma; normal con varianza conocida y normal; normal con las dos desconocidas y normal-gamma inversa; multinomial y Dirichlet, que es del cap. 13.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-1))

*Diagrama: **Cómo actualizar según el modelo.** Si la verosimilitud es de una familia exponencial, hay conjugada; si esa conjugada expresa lo que se sabe, se actualiza sumando; si la creencia tiene varias modas, una mezcla de conjugadas; si nada de eso, una malla o muestras de Monte Carlo por cadenas de Markov (MCMC, *Markov chain Monte Carlo*).* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-2))

## Beta-binomial: la previa como pseudo-observaciones

**Teorema 2.3** (beta-binomial). Si $y\mid p\sim\text{Bin}(n,p)$ y $p\sim\text{Beta}(a,b)$ con $a,b>0$, entonces

$$
p\mid y\sim\text{Beta}(a+y,\;b+n-y),\qquad m(y)=\binom ny\frac{B(a+y,\,b+n-y)}{B(a,b)}.\tag{2.1}
$$

**Demostración · [Teorema 2.3](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-betabin).** Por Bayes, $\pi(p\mid y)\propto p^{a-1}(1-p)^{b-1}\cdot p^y(1-p)^{n-y}=p^{a+y-1}(1-p)^{b+n-y-1}$ en $(0,1)$, que es el núcleo de la $\text{Beta}(a+y,b+n-y)$; como las dos funciones son densidades proporcionales, son iguales. La evidencia es $m(y)=\int_0^1\binom ny p^y(1-p)^{n-y}\frac{p^{a-1}(1-p)^{b-1}}{B(a,b)}dp=\binom ny\frac{B(a+y,b+n-y)}{B(a,b)}$, por la definición de la función beta. $\blacksquare$

∎

**Corolario 2.4** (la media posterior es un promedio). La media posterior es

$$
E(p\mid y)=\frac{a+y}{a+b+n}=w\,\frac a{a+b}+(1-w)\,\frac yn,\qquad w=\frac{a+b}{a+b+n}.\tag{2.2}
$$

**Demostración · [Corolario 2.4](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-promedio).** $w\frac a{a+b}=\frac a{a+b+n}$ y $(1-w)\frac yn=\frac n{a+b+n}\cdot\frac yn=\frac y{a+b+n}$; la suma es $\frac{a+y}{a+b+n}$, la media de la $\text{Beta}(a+y,b+n-y)$. $\blacksquare$

∎

La lectura es la del título: la previa $\text{Beta}(a,b)$ actúa como si ya se hubieran visto $a$ defectuosas y $b$ buenas, $a+b$ **pseudo-observaciones** (*pseudo-observations*). El peso de la previa, $w$, es la fracción que esas celdas ficticias representan del total. La cuenta es exacta para la media; para la forma de la densidad, la equivalencia es con $a-1$ y $b-1$ (la uniforme, $a=b=1$, no aporta ninguna celda a la verosimilitud), y por eso la moda posterior es $(a+y-1)/(a+b+n-2)$.

**Ejemplo 2.5** (la fábrica con tres previas). Con 12 defectuosas en 300: la previa de la experiencia, $\text{Beta}(3,97)$, da $\text{Beta}(15,385)$, media 0,0375, con $w=100/400=0{,}25$. La uniforme, $\text{Beta}(1,1)$, da $\text{Beta}(13,289)$, media 0,0430 e intervalo central del 95 % (0,0232; 0,0686). La de Jeffreys, $\text{Beta}(\frac12,\frac12)$, da $\text{Beta}(12{,}5;\,288{,}5)$, media 0,0415 e intervalo (0,0220; 0,0667). Las dos previas «planas» pesan 2 y 1 celdas contra 300: casi no mueven nada, y la media queda cerca de la proporción observada, 0,04. La de la fábrica pesa 100 y tira la media hacia el 3 %. El [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html) discute cuál elegir.

*Diagrama: **La familia beta en una cuadrícula.** Dieciséis densidades con $a$ y $b$ entre ½, 1, 3 y 10: en U con ½ y ½, plana con 1 y 1, simétricas cuando $a=b$, cargadas a la izquierda cuando $a<b$, como la previa de la fábrica, y cada vez más angostas al crecer $a+b$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-3))

*Diagrama: **La previa como pseudo-observaciones.** Tres barras de celdas: las 100 ficticias de Beta(3, 97), las 300 reales de los seis lotes y las 400 de la posterior Beta(15, 385). La media posterior, $0{,}25\cdot0{,}03+0{,}75\cdot0{,}04=0{,}0375$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-4))

> **Laboratorio interactivo: Arrastra los parámetros a y b de la beta y los conteos observados: la posterior se recalcula y se lee como a + éxitos, b + fracasos**
>
> Mueve $a$, $b$, las defectuosas $y$ y las celdas $n$. La gráfica dibuja la previa, la verosimilitud escalada para que tenga área 1 y la posterior; la barra de abajo cuenta las celdas ficticias de la previa junto a las reales. La lectura escribe la suma $\text{Beta}(a+y;\,b+n-y)$, la media como promedio ponderado y el intervalo del 95 %. Prueba «Solo el lote 1» con la previa de la fábrica y con la uniforme: con 50 celdas, la previa todavía decide mucho.
>
> La barra de abajo cuenta celdas: lo que aporta la previa (a + b «celdas ficticias») y lo que aportan los datos (n celdas reales). La media posterior es el promedio de las dos proporciones, ponderado por esos tamaños.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-1

## Gamma-Poisson y gamma-exponencial

**Observación 2.6** (la gamma con forma y tasa). En todo el curso, $\text{Gamma}(\alpha,\beta)$ tiene **forma** (*shape*) $\alpha>0$ y **tasa** (*rate*) $\beta>0$: densidad $\frac{\beta^\alpha}{\Gamma(\alpha)}\lambda^{\alpha-1}e^{-\beta\lambda}$ para $\lambda>0$, media $\alpha/\beta$ y varianza $\alpha/\beta^2$. Es la convención de Inferencia. Ojo con el software: `scipy.stats.gamma(a, scale=1/b)` pide la **escala** $1/\beta$, mientras que `dgamma(x, shape, rate)` de R y `pm.Gamma("l", alpha=a, beta=b)` de PyMC usan la tasa. La **gamma inversa** $\Gamma^{-1}(\alpha,\beta)$ es la ley de $1/\lambda$ con $\lambda\sim\text{Gamma}(\alpha,\beta)$: densidad $\frac{\beta^\alpha}{\Gamma(\alpha)}x^{-\alpha-1}e^{-\beta/x}$ y media $\beta/(\alpha-1)$ si $\alpha>1$.

**Teorema 2.7** (gamma-Poisson). Si $y_1,\dots,y_n\mid\lambda$ son independientes $\text{Poi}(\lambda)$ y $\lambda\sim\text{Gamma}(\alpha,\beta)$, entonces $\lambda\mid y\sim\text{Gamma}(\alpha+S,\ \beta+n)$, con $S=\sum y_i$.

**Demostración · [Teorema 2.7](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-gampois).** La verosimilitud es $\prod_i e^{-\lambda}\lambda^{y_i}/y_i!\propto\lambda^Se^{-n\lambda}$. Multiplicada por la previa, $\lambda^{\alpha-1}e^{-\beta\lambda}$, da $\lambda^{\alpha+S-1}e^{-(\beta+n)\lambda}$, el núcleo de la $\text{Gamma}(\alpha+S,\beta+n)$. $\blacksquare$

∎

La forma suma los **conteos** y la tasa suma el **número de días**: la previa $\text{Gamma}(\alpha,\beta)$ vale como $\beta$ días ficticios con $\alpha$ fallas. La media posterior es otra vez un promedio: $\frac{\alpha+S}{\beta+n}=\frac{\beta}{\beta+n}\cdot\frac\alpha\beta+\frac n{\beta+n}\cdot\bar y$.

**Proposición 2.8** (la predictiva es binomial negativa). Con $\lambda\mid y\sim\text{Gamma}(\alpha',\beta')$, el conteo de un día nuevo tiene predictiva

$$
P(\tilde y=k\mid y)=\frac{\Gamma(\alpha'+k)}{\Gamma(\alpha')\,k!}\Bigl(\frac{\beta'}{\beta'+1}\Bigr)^{\alpha'}\Bigl(\frac1{\beta'+1}\Bigr)^{k},\qquad k=0,1,2,\dots,\tag{2.3}
$$

una **binomial negativa** (*negative binomial*) con media $\alpha'/\beta'$ y varianza $\frac{\alpha'}{\beta'}\bigl(1+\frac1{\beta'}\bigr)$.

**Demostración · [Proposición 2.8](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-binneg).** Por la [proposición de la predictiva del cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), $P(\tilde y=k\mid y)=\int_0^\infty\frac{e^{-\lambda}\lambda^k}{k!}\cdot\frac{\beta'^{\alpha'}}{\Gamma(\alpha')}\lambda^{\alpha'-1}e^{-\beta'\lambda}d\lambda=\frac{\beta'^{\alpha'}}{k!\,\Gamma(\alpha')}\int_0^\infty\lambda^{\alpha'+k-1}e^{-(\beta'+1)\lambda}d\lambda$. La integral es $\Gamma(\alpha'+k)/(\beta'+1)^{\alpha'+k}$, y reordenando sale [(2.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-binneg). Por la esperanza y la varianza totales, $E(\tilde y)=E(\lambda)=\alpha'/\beta'$ y $\text{Var}(\tilde y)=E(\lambda)+\text{Var}(\lambda)=\alpha'/\beta'+\alpha'/\beta'^2$. $\blacksquare$

∎

**Ejemplo 2.9** (las fallas por día). La línea está diseñada para 2,5 fallas por día y la previa es $\text{Gamma}(5,2)$: media 2,5, con el peso de 2 días. Con 127 fallas en 60 días, la posterior es $\text{Gamma}(132,62)$, media $2{,}1290=\frac{2}{62}\cdot2{,}5+\frac{60}{62}\cdot2{,}1167$, desviación 0,1853 e intervalo central del 95 % (1,7813; 2,5073), parecido al de Garwood de Inferencia, (1,765; 2,518). La probabilidad posterior de que la tasa esté por debajo de la nominal es $P(\lambda<2{,}5\mid y)=0{,}9729$. La predictiva de mañana da $P(0)=0{,}121$, $P(1)=0{,}254$, $P(2)=0{,}268$, $P(3)=0{,}190$, $P(4)=0{,}102$ y $P(5)=0{,}044$. Ojo: la varianza muestral de los conteos, 2,5794, supera a su media, 2,1167, más de lo que la Poisson permite; el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) compara este modelo con una binomial negativa para los datos.

El mismo par sirve para tiempos. Si la vida de una batería es exponencial con tasa $\lambda$, la gamma vuelve a ser conjugada, con los papeles cambiados.

**Teorema 2.10** (gamma-exponencial). Si $t_1,\dots,t_n\mid\lambda$ son independientes $\text{Exp}(\lambda)$ (densidad $\lambda e^{-\lambda t}$) y $\lambda\sim\text{Gamma}(\alpha,\beta)$, entonces $\lambda\mid t\sim\text{Gamma}(\alpha+n,\ \beta+\sum t_i)$.

**Demostración · [Teorema 2.10](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-gamexp).** $\prod_i\lambda e^{-\lambda t_i}\cdot\lambda^{\alpha-1}e^{-\beta\lambda}=\lambda^{\alpha+n-1}e^{-(\beta+\sum t_i)\lambda}$. $\blacksquare$

∎

Ahora la forma cuenta las **fallas** y la tasa suma el **tiempo de exposición**. En Inferencia, la fábrica probó 40 baterías en el banco de vida acelerada, con vidas que suman 49 254 horas. Con la previa $\text{Gamma}(2;\,2000)$ para la tasa (media 0,001 fallas por hora), la posterior es $\text{Gamma}(42;\,51\,254)$, y la vida media $\theta=1/\lambda$ tiene media posterior $51\,254/41=1250{,}1$ horas e intervalo del 95 % (921,5; 1693,2) horas.

*Diagrama: **La gamma posterior, día a día.** La previa Gamma(5, 2) y las posteriores tras los días 1, 5, 10 y 60: Gamma(9, 3), Gamma(15, 7), Gamma(25, 12) y Gamma(132, 62), cada vez más angosta, con la línea de 2,5 fallas por día.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-5))

> **Laboratorio interactivo: Gamma-Poisson: llegan conteos de fallas día a día y mira la gamma posterior actualizarse sumando el conteo a α y uno a β**
>
> «Siguiente día» agrega las fallas de un día en el orden en que llegaron; «Diez días», «Los 60 días» y «Animar» avanzan más rápido. La gráfica dibuja la previa, la posterior y las anteriores en trazo tenue, y abajo las barras de los conteos que ya llegaron. La lectura da la suma, la posterior, su intervalo, $P(\lambda<2{,}5)$ y la predictiva de mañana. Sube $\beta_0$ a 10 con $\alpha_0=25$: la previa vale diez días y tarda en ceder.
>
> Gamma con forma y tasa: media α/β. Cada día suma su conteo a α y suma 1 a β. Los conteos son las 60 fallas por día de la fábrica, en el orden en que llegaron.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-3

### Práctica (en la terminal): La posterior gamma, deducida con SymPy

Vas a multiplicar la densidad gamma por la verosimilitud de Poisson con símbolos, integrar y reconocer otra gamma, y luego sustituir las fallas de la fábrica. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `gamma_poisson.py` en la carpeta.

```
"""Gamma por Poisson con SymPy: la posterior de la tasa diaria de fallas es otra gamma.

Uso: python gamma_poisson.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import sympy as sp
from celdas import cargar

lam, a, b = sp.symbols("lambda alpha beta", positive=True)
n, S = sp.symbols("n S", positive=True)

# previa Gamma(alpha, beta) con forma y TASA: media alpha/beta
previa = b**a / sp.gamma(a) * lam**(a - 1) * sp.exp(-b * lam)
# verosimilitud de n días con S fallas en total; el factor 1/prod(y_i!) no depende de lambda
verosim = lam**S * sp.exp(-n * lam)

nucleo = sp.powsimp(previa * verosim / (b**a / sp.gamma(a)), force=True)
print("previa x verosimilitud, sin constantes:", nucleo)
area = sp.integrate(nucleo, (lam, 0, sp.oo), conds="none")
print("área:", sp.simplify(area))
posterior = sp.simplify(nucleo / area)
print("posterior:", posterior)

forma, tasa = a + S, b + n
gamma_nueva = tasa**forma / sp.gamma(forma) * lam**(forma - 1) * sp.exp(-tasa * lam)
print("¿es Gamma(alpha + S, beta + n)?", sp.simplify(posterior / gamma_nueva) == 1)
media = sp.simplify(sp.integrate(lam * posterior, (lam, 0, sp.oo), conds="none"))
print("media posterior:", media)

# los datos de la fábrica: previa Gamma(5, 2), media 2,5 fallas por día
d = cargar("fallas")
datos = {a: 5, b: 2, S: int(d["fallas"].sum()), n: len(d)}
print(f"\n{datos[n]} días, {datos[S]} fallas en total")
print("posterior: Gamma(", forma.subs(datos), ",", tasa.subs(datos), ")")
print("media posterior:", media.subs(datos), "=", sp.N(media.subs(datos), 6))
# uno por uno: cada día suma su conteo a la forma y 1 a la tasa
f, t = 5, 2
for dia, y in enumerate(d["fallas"][:5], start=1):
    f, t = f + int(y), t + 1
    print(f"día {dia}: {y} fallas -> Gamma({f}, {t}), media {sp.Rational(f, t)} = {f / t:.4f}")
```

2. Ejecútalo:

```
python gamma_poisson.py
```

**Qué observar:** el producto sin constantes es `lambda**(S + alpha - 1)*exp(-lambda*(beta + n))`, su área es $\Gamma(S+\alpha)/(\beta+n)^{S+\alpha}$ y SymPy confirma que la posterior es $\text{Gamma}(\alpha+S,\beta+n)$, con media $(S+\alpha)/(\beta+n)$. La forma cambia con los **datos**, a través de la suma $S$; la tasa cambia solo con el **tamaño de la muestra** $n$: dos semanas con los mismos días pero más fallas dan la misma tasa y distinta forma. Con la fábrica, 127 fallas en 60 días llevan a $\text{Gamma}(132,62)$ con media $66/31=2{,}12903$, y los cinco primeros días pasan por $\text{Gamma}(9,3)$, $(10,4)$, $(11,5)$, $(14,6)$ y $(15,7)$, con medias 3, 2,5, 2,2, 2,3333 y 2,1429.

## Normal con varianza conocida: la media posterior como promedio ponderado por precisiones

Para la autonomía de una batería, el modelo es normal. Si la variación entre baterías, $\sigma$, se conoce por la experiencia, el único parámetro es la media $\mu$.

**Teorema 2.11** (normal-normal). Si $y_1,\dots,y_n\mid\mu$ son independientes $N(\mu,\sigma^2)$ con $\sigma$ conocida y $\mu\sim N(\mu_0,\tau_0^2)$, entonces $\mu\mid y\sim N(\mu_n,\tau_n^2)$ con

$$
\frac1{\tau_n^2}=\frac1{\tau_0^2}+\frac n{\sigma^2},\qquad \mu_n=\frac{\mu_0/\tau_0^2+n\bar y/\sigma^2}{1/\tau_0^2+n/\sigma^2}.\tag{2.4}
$$

**Demostración · [Teorema 2.11](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-normal).** La idea: el logaritmo de la posterior es un polinomio de grado 2 en $\mu$, y completar el cuadrado da su media y su varianza.

Como $\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\bar y-\mu)^2$ y el primer sumando no depende de $\mu$, la verosimilitud es $\propto\exp\{-\frac n{2\sigma^2}(\mu-\bar y)^2\}$. Con la previa,

$$
-2\log\pi(\mu\mid y)=\frac{(\mu-\mu_0)^2}{\tau_0^2}+\frac{n(\mu-\bar y)^2}{\sigma^2}+c=\Bigl(\frac1{\tau_0^2}+\frac n{\sigma^2}\Bigr)\mu^2-2\mu\Bigl(\frac{\mu_0}{\tau_0^2}+\frac{n\bar y}{\sigma^2}\Bigr)+c'.
$$

Con $P=1/\tau_0^2+n/\sigma^2$ y $Q=\mu_0/\tau_0^2+n\bar y/\sigma^2$, eso es $P\mu^2-2Q\mu+c'=P(\mu-Q/P)^2+c''$. Entonces $\pi(\mu\mid y)\propto\exp\{-\frac P2(\mu-Q/P)^2\}$, el núcleo de $N(Q/P,1/P)$, que es [(2.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-normal). $\blacksquare$

∎

La **precisión** (*precision*) es el inverso de la varianza, y el teorema dice dos cosas con ella: las precisiones **se suman**, y la media posterior es el **promedio** de la media previa y de $\bar y$, pesadas por sus precisiones. La previa vale lo que $\sigma^2/\tau_0^2$ observaciones.

**Ejemplo 2.12** (la autonomía con σ conocida). Con $\sigma=0{,}9$ h y la previa $N(12;\,0{,}3^2)$ (la ficha técnica promete 12 horas): la precisión de la previa es $1/0{,}09=11{,}11$ y la de las 20 baterías, $20/0{,}81=24{,}69$; la posterior tiene precisión 35,80, desviación 0,1671 y media

$$
\mu_n=\frac{11{,}11\cdot12+24{,}69\cdot11{,}645}{35{,}80}=11{,}7552,
$$

con peso 0,3103 para la previa, que vale $0{,}81/0{,}09=9$ baterías. El intervalo central del 95 % es (11,4276; 12,0827). La predictiva de una batería nueva es $N(11{,}7552;\ 0{,}1671^2+0{,}9^2)$, con desviación 0,9154: casi toda su incertidumbre es la variación entre baterías, no la de $\mu$.

*Diagrama: **Dos campanas y la posterior.** La previa N(12; 0,3²), la verosimilitud de la media muestral N(11,645; 0,9²/20) y la posterior N(11,7552; 0,1671²), entre las dos y más angosta. Al lado, las barras de las precisiones: 11,11 más 24,69 igual a 35,80.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-6))

> **Laboratorio interactivo: Normal-normal: mueve la precisión de la previa y la de los datos y mira hacia dónde se inclina la media posterior**
>
> Mueve la media y la desviación de la previa, la desviación de una batería, el número de baterías y la media muestral. La gráfica dibuja las tres campanas, y la balanza de abajo reparte el peso de la media posterior entre la previa y los datos. La lectura escribe las precisiones, el promedio ponderado y cuántas baterías vale la previa. Con $\tau_0$ grande, la posterior se pega a la verosimilitud; con $n=1$, a la previa.
>
> La precisión es 1/varianza. La de la previa es 1/τ₀² y la de los datos, n/σ². La posterior suma las dos precisiones y pondera las medias con ellas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-2

## Normal con media y varianza desconocidas: la normal-gamma inversa y la t de Student marginal

Si tampoco se conoce $\sigma^2$, hace falta una previa conjunta para $(\mu,\sigma^2)$. La conjugada no es el producto de una normal y una gamma inversa independientes, sino una en que la incertidumbre sobre $\mu$ crece con $\sigma^2$.

**Definición 2.13** (normal-gamma inversa). El par $(\mu,\sigma^2)$ tiene distribución **normal-gamma inversa** (*normal-inverse-gamma*) $\text{N}\Gamma^{-1}(\mu_0,\kappa_0,\alpha_0,\beta_0)$ si $\sigma^2\sim\Gamma^{-1}(\alpha_0,\beta_0)$ y $\mu\mid\sigma^2\sim N(\mu_0,\sigma^2/\kappa_0)$. Su densidad es

$$
\pi(\mu,\sigma^2)\propto(\sigma^2)^{-\alpha_0-3/2}\exp\Bigl\{-\frac{2\beta_0+\kappa_0(\mu-\mu_0)^2}{2\sigma^2}\Bigr\}.\tag{2.5}
$$

$\kappa_0$ se lee como el número de observaciones ficticias detrás de $\mu_0$.

**Teorema 2.14** (posterior normal-gamma inversa). Si $y_1,\dots,y_n\mid\mu,\sigma^2$ son independientes $N(\mu,\sigma^2)$ y $(\mu,\sigma^2)\sim\text{N}\Gamma^{-1}(\mu_0,\kappa_0,\alpha_0,\beta_0)$, la posterior es $\text{N}\Gamma^{-1}(\mu_n,\kappa_n,\alpha_n,\beta_n)$ con

$$
\kappa_n=\kappa_0+n,\quad \mu_n=\frac{\kappa_0\mu_0+n\bar y}{\kappa_n},\quad \alpha_n=\alpha_0+\frac n2,\quad \beta_n=\beta_0+\frac{(n-1)s^2}2+\frac{\kappa_0n(\bar y-\mu_0)^2}{2\kappa_n},\tag{2.6}
$$

donde $s^2$ es la varianza muestral.

**Demostración · [Teorema 2.14](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-nig-post).** La verosimilitud es $(\sigma^2)^{-n/2}\exp\{-[(n-1)s^2+n(\bar y-\mu)^2]/(2\sigma^2)\}$, por la misma descomposición de la suma de cuadrados del [Teorema 2.11](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-normal). Multiplicada por [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig), el exponente de $\sigma^2$ pasa a $-(\alpha_0+n/2)-3/2$ y el numerador del exponencial es $2\beta_0+(n-1)s^2+\kappa_0(\mu-\mu_0)^2+n(\mu-\bar y)^2$. Los dos últimos sumandos cumplen

$$
\kappa_0(\mu-\mu_0)^2+n(\mu-\bar y)^2=\kappa_n(\mu-\mu_n)^2+\frac{\kappa_0n}{\kappa_n}(\bar y-\mu_0)^2,
$$

que se comprueba desarrollando: los coeficientes de $\mu^2$ son $\kappa_0+n=\kappa_n$ a los dos lados; los de $\mu$, $-2(\kappa_0\mu_0+n\bar y)=-2\kappa_n\mu_n$; y los términos constantes, $\kappa_0\mu_0^2+n\bar y^2$ contra $\kappa_n\mu_n^2+\frac{\kappa_0n}{\kappa_n}(\bar y-\mu_0)^2=\frac{(\kappa_0\mu_0+n\bar y)^2+\kappa_0n(\bar y-\mu_0)^2}{\kappa_n}=\frac{(\kappa_0+n)(\kappa_0\mu_0^2+n\bar y^2)}{\kappa_n}$. Así el numerador es $2\beta_n+\kappa_n(\mu-\mu_n)^2$ y la posterior tiene la forma [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig) con los nuevos hiperparámetros. $\blacksquare$

∎

**Corolario 2.15** (la t de Student marginal). Bajo la posterior del [Teorema 2.14](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-nig-post), la media sola tiene distribución $t$ de Student con $2\alpha_n$ grados de libertad, posición $\mu_n$ y escala $\sqrt{\beta_n/(\alpha_n\kappa_n)}$: $\mu\mid y\sim t_{2\alpha_n}\bigl(\mu_n,\sqrt{\beta_n/(\alpha_n\kappa_n)}\bigr)$. Y $\sigma^2\mid y\sim\Gamma^{-1}(\alpha_n,\beta_n)$.

**Demostración · [Corolario 2.15](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-t).** La marginal de $\sigma^2$ sale de la definición. Para $\mu$, se integra $\sigma^2$ en [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig) con los parámetros posteriores. Con $C=2\beta_n+\kappa_n(\mu-\mu_n)^2$ y el cambio $u=C/(2\sigma^2)$, $\int_0^\infty(\sigma^2)^{-\alpha_n-3/2}e^{-C/(2\sigma^2)}d\sigma^2=\Gamma(\alpha_n+\tfrac12)\,(C/2)^{-(\alpha_n+1/2)}$. Como función de $\mu$, eso es proporcional a

$$
\Bigl[1+\frac{\kappa_n(\mu-\mu_n)^2}{2\beta_n}\Bigr]^{-(2\alpha_n+1)/2}=\Bigl[1+\frac1\nu\Bigl(\frac{\mu-\mu_n}{e}\Bigr)^2\Bigr]^{-(\nu+1)/2},
$$

con $\nu=2\alpha_n$ y $e^2=\beta_n/(\alpha_n\kappa_n)$, que es el núcleo de la $t_\nu(\mu_n,e)$. $\blacksquare$

∎

La $t$ aparece por la misma razón que en Inferencia: no conocer $\sigma$ engorda las colas. Aquí lo hace promediando normales con distintas varianzas, pesadas por la posterior de $\sigma^2$.

**Ejemplo 2.16** (la autonomía sin conocer σ). Con la previa $\mu_0=12$, $\kappa_0=1$, $\alpha_0=2$, $\beta_0=0{,}81$ (una batería ficticia en 12 horas y una varianza previa con media $0{,}81/1=0{,}81$) y las 20 baterías ($\bar y=11{,}645$, $s^2=0{,}4995$): $\kappa_n=21$, $\mu_n=(12+20\cdot11{,}645)/21=11{,}6619$, $\alpha_n=12$ y $\beta_n=0{,}81+4{,}7453+0{,}0600=5{,}6154$. La media sigue una $t_{24}(11{,}6619;\,0{,}1493)$, con intervalo del 95 % (11,3538; 11,9700); el intervalo $t$ clásico de Inferencia era (11,314; 11,976). La varianza tiene media posterior $5{,}6154/11=0{,}5105$ e intervalo (0,2853; 0,9056).

*Diagrama: **La posterior conjunta de $(\mu,\sigma^2)$.** Curvas de nivel de la normal-gamma inversa posterior, más estiradas hacia varianzas grandes, y arriba la marginal $t_{24}(11{,}6619;\,0{,}1493)$ con su intervalo del 95 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-7))

*Diagrama: **La cuenta de la normal-gamma inversa.** La previa y la muestra entran; salen $\kappa_n$ y $\mu_n$, luego $\alpha_n$ y $\beta_n$ con sus tres sumandos, y al final las dos marginales: la $t$ de la media y la gamma inversa de la varianza.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-8))

> **Laboratorio interactivo: Calculadora de la normal-gamma inversa: introduce una muestra y sigue los pasos intermedios hasta la t de Student marginal de la media**
>
> Escribe una muestra o usa la de las 20 baterías, y elige $\mu_0$, $\kappa_0$, $\alpha_0$ y $\beta_0$. La lectura sigue los cuatro pasos: la muestra, la media, la varianza y la $t$ marginal, y compara con el intervalo $t$ clásico. La gráfica dibuja la previa marginal de $\mu$, la posterior y, debajo, el intervalo clásico; la segunda, la gamma inversa de $\sigma^2$. Con «Solo las 5 primeras», mira cuánto más ancha queda la $t$ y cuánto pesa la previa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-5

## Teorema: toda familia exponencial tiene una familia conjugada (demostración)

Los cinco pares anteriores no son coincidencias. Todos los modelos son **familias exponenciales** ([Inferencia, cap. 4](https://aaramirez.github.io/mate-inferencia/04-suficiencia-y-familia-exponencial.html)), y en esas familias la conjugada se construye copiando la forma de la verosimilitud.

**Definición 2.17** (familia exponencial). Un modelo es una **familia exponencial** (*exponential family*) con estadístico $T:\mathcal Y\to\mathbb R^k$ si

$$
p(y\mid\theta)=h(y)\exp\{\eta(\theta)\cdot T(y)-A(\theta)\},\tag{2.7}
$$

con $h\ge0$, $\eta(\theta)\in\mathbb R^k$ y $A(\theta)$ la función que hace que la densidad integre 1. Para $n$ datos independientes, la verosimilitud es $\prod_ih(y_i)\cdot\exp\{\eta(\theta)\cdot\sum_iT(y_i)-nA(\theta)\}$, y $\sum_iT(y_i)$ es suficiente.

**Teorema 2.18** (toda familia exponencial tiene conjugada). Para $\chi\in\mathbb R^k$ y $\nu\in\mathbb R$, sea $K(\chi,\nu)=\int\exp\{\eta(\theta)\cdot\chi-\nu A(\theta)\}\,d\theta$, y sea $H=\{(\chi,\nu):K(\chi,\nu)<\infty\}$, que se supone no vacío. La familia

$$
\pi(\theta\mid\chi,\nu)=\frac{\exp\{\eta(\theta)\cdot\chi-\nu A(\theta)\}}{K(\chi,\nu)},\qquad(\chi,\nu)\in H,\tag{2.8}
$$

es conjugada de [(2.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-famexp): con datos $y_1,\dots,y_n$ de evidencia finita, la posterior es $\pi\bigl(\theta\mid\chi+\sum_iT(y_i),\ \nu+n\bigr)$.

**Demostración · [Teorema 2.18](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-conj-exp).** La idea: la previa y la verosimilitud son exponenciales de la misma combinación de $\eta(\theta)$ y $A(\theta)$, y al multiplicarlas los coeficientes se suman.

Por Bayes, $\pi(\theta\mid y)\propto\exp\{\eta\cdot\chi-\nu A\}\cdot\exp\{\eta\cdot\textstyle\sum T(y_i)-nA\}=\exp\{\eta(\theta)\cdot(\chi+\sum T(y_i))-(\nu+n)A(\theta)\}$, porque los factores $h(y_i)$ y $1/K(\chi,\nu)$ no dependen de $\theta$. Falta ver que los nuevos hiperparámetros están en $H$, es decir, que ese núcleo tiene área finita. Su área es

$$
K\bigl(\chi+\textstyle\sum T,\,\nu+n\bigr)=K(\chi,\nu)\displaystyle\int\pi(\theta\mid\chi,\nu)\prod_i\frac{p(y_i\mid\theta)}{h(y_i)}\,d\theta=\frac{K(\chi,\nu)\,m(y)}{\prod_ih(y_i)},
$$

finita porque la evidencia lo es (y $h(y_i)>0$ para datos posibles). Dividir el núcleo por esa área da $\pi(\theta\mid\chi+\sum T,\nu+n)$. $\blacksquare$

∎

La recta final de la demostración da además la evidencia en fórmula: $m(y)=\prod_ih(y_i)\cdot K(\chi+\sum T,\nu+n)/K(\chi,\nu)$, un cociente de constantes de normalización, como [(2.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-betabin). La lectura de los hiperparámetros es la de siempre: $\nu$ es el tamaño de la muestra ficticia y $\chi$, la suma de sus estadísticos. Persi Diaconis y Donald Ylvisaker mostraron en 1979 que, con el parámetro natural, estas previas son las únicas para las que la media posterior de $E(T\mid\theta)$ es lineal en los datos: $\frac{\chi+\sum T(y_i)}{\nu+n}$. Se enuncia sin demostración.

**Ejemplo 2.19** (las tres conjugadas desde el teorema). **Bernoulli.** $p^y(1-p)^{1-y}=\exp\{y\log\frac p{1-p}+\log(1-p)\}$: $T(y)=y$, $\eta=\log\frac p{1-p}$, $A=-\log(1-p)$. La conjugada es $\exp\{\chi\log\frac p{1-p}+\nu\log(1-p)\}=p^\chi(1-p)^{\nu-\chi}$: una $\text{Beta}(\chi+1,\nu-\chi+1)$. **Poisson.** $\frac1{y!}\exp\{y\log\lambda-\lambda\}$: la conjugada es $\lambda^\chi e^{-\nu\lambda}$, una $\text{Gamma}(\chi+1,\nu)$. **Normal con $\sigma$ conocida.** $h(y)\exp\{\frac{\mu}{\sigma^2}y-\frac{\mu^2}{2\sigma^2}\}$: la conjugada es $\exp\{\frac{\chi\mu}{\sigma^2}-\frac{\nu\mu^2}{2\sigma^2}\}$, una $N(\chi/\nu,\ \sigma^2/\nu)$, y la posterior $N\bigl(\frac{\chi+\sum y_i}{\nu+n},\frac{\sigma^2}{\nu+n}\bigr)$ es [(2.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-normal) con $\tau_0^2=\sigma^2/\nu$.

¿Y los modelos que no son familia exponencial? La uniforme en $(0,\theta)$ tiene conjugada, la Pareto, aunque su soporte depende de $\theta$; pero la mayoría, como la $t$ de Student, la logística o las mezclas de normales, no tienen un estadístico suficiente de dimensión fija ni una conjugada útil. Para ellos está la computación del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

*Diagrama: **De la familia exponencial a su conjugada.** La verosimilitud de $n$ datos, la previa con la misma forma en $\theta$ y la posterior con $\chi+\sum T(y_i)$ y $\nu+n$; abajo, los tres casos: Bernoulli y beta, Poisson y gamma, normal y normal.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-9))

## Mezclas de conjugadas para previas con varias modas

La previa de la fábrica tiene una sola joroba. Pero supón que el jefe de planta dice: «casi siempre la línea anda en 3 %, pero una de cada cinco veces que la reviso tiene una falla de calibración y sube a 10 %». Ninguna beta tiene dos modas en $(0,1)$ (solo la forma en U, con las dos en los extremos). Una **mezcla** sí.

**Proposición 2.20** (las mezclas de conjugadas son conjugadas). Si $\pi(\theta)=\sum_kw_k\pi_k(\theta)$, con pesos $w_k\ge0$ que suman 1 y cada $\pi_k$ en una familia conjugada, la posterior es la mezcla de las posteriores de cada componente,

$$
\pi(\theta\mid y)=\sum_kw_k'\,\pi_k(\theta\mid y),\qquad w_k'=\frac{w_k\,m_k(y)}{\sum_jw_j\,m_j(y)},\tag{2.9}
$$

donde $m_k(y)=\int p(y\mid\theta)\pi_k(\theta)\,d\theta$ es la evidencia de la componente $k$.

**Demostración · [Proposición 2.20](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-mezcla).** $p(y\mid\theta)\pi(\theta)=\sum_kw_k\,p(y\mid\theta)\pi_k(\theta)=\sum_kw_k\,m_k(y)\,\pi_k(\theta\mid y)$, por Bayes en cada componente. Integrando en $\theta$, $m(y)=\sum_kw_km_k(y)$. Dividir la primera igualdad por $m(y)$ da [(2.9)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-mezcla). $\blacksquare$

∎

Los pesos se actualizan por **qué tan bien predijo cada componente los datos**: es una comparación de modelos en miniatura, la del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html). Y la familia de las mezclas finitas de conjugadas es muy rica: Dalal y Hall mostraron en 1983 que con ellas se aproxima cualquier previa tanto como se quiera.

**Ejemplo 2.21** (línea en orden o falla de calibración). La previa es $0{,}8\,\text{Beta}(3,97)+0{,}2\,\text{Beta}(10,90)$, con media 0,044. Con los 12 de 300, cada componente se actualiza como siempre, a $\text{Beta}(15,385)$ y $\text{Beta}(22,378)$, y los pesos pasan a 0,96 y 0,04: los datos casi descartan la falla de calibración, y la media posterior es 0,0382. Si en cambio un lote de 50 trajera 6 defectuosas, los pesos pasarían a 0,25 y 0,75, y la media a 0,0949. Con 21 de 300 (proporción 0,07, en el medio) quedarían 0,54 y 0,46: las dos jorobas siguen vivas.

*Diagrama: **Una mezcla de dos betas como previa.** La previa con dos jorobas y la posterior con 12 de 300, que se queda con la de 3 % (pesos 0,96 y 0,04), y con 6 de 50, que se queda con la de 10 % (0,25 y 0,75).* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-diagrama-10))

> **Laboratorio interactivo: Mezcla de dos betas como previa: mueve los pesos y los datos y mira cuál de las dos modas sobrevive en la posterior**
>
> Mueve el peso previo de «línea en orden», la tasa típica de la falla de calibración y los datos. La gráfica dibuja la previa mezcla, la posterior mezcla y sus dos componentes ya pesadas. La lectura da los pesos posteriores, el cociente de las evidencias y la media. Busca la proporción observada en que los pesos quedan mitad y mitad con 300 celdas, y repite con 50: con menos datos, la previa decide más.
>
> Dos hipótesis sobre la línea: «en orden», Beta(3, 97), alrededor de 3 %, y «falla de calibración», una beta con el mismo peso de 100 celdas alrededor de la tasa que elijas. Cada componente se actualiza como siempre; los pesos cambian según qué tan bien predijo cada una los datos.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#02-lab-4

> **En la práctica.** **Conjugadas en los sistemas de hoy.** Las plataformas de pruebas A/B calculan la posterior beta de cada tasa de conversión con la fórmula de este capítulo, sin muestreo, y la actualizan en cada consulta. En confiabilidad, la pareja gamma-Poisson es el modelo estándar para tasas de falla de equipos con datos de muchas plantas: las bases de datos de la industria publican tasas en forma de previas gamma, y cada operador las actualiza con sus propias horas y fallas. El filtro de Kalman del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html) es el teorema normal-normal aplicado en cada paso de tiempo. En el software, `scipy.stats` tiene `beta`, `gamma`, `invgamma`, `betabinom` y `nbinom`; PyMC y Stan no necesitan conjugadas, pero se usan para comprobar contra ellas ([cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)).

## Ejercicios

**Ejercicio 2.1** ★☆☆. Con la previa de Jeffreys $\text{Beta}(\frac12,\frac12)$ y 12 defectuosas en 300, escribe la posterior, su media y el peso de la previa en esa media.

**Pista.** Suma $y$ al primer parámetro y $n-y$ al segundo; $w=(a+b)/(a+b+n)$.

**Solución.** $\text{Beta}(12{,}5;\,288{,}5)$, media $12{,}5/301=0{,}0415$, con $w=1/301=0{,}0033$.

**Ejercicio 2.2** ★☆☆. Con la previa $\text{Gamma}(5,2)$ y los diez primeros días (4, 1, 1, 3, 1, 0, 3, 0, 2, 5), ¿cuál es la posterior de la tasa diaria y su media?

**Pista.** $S=20$ y $n=10$.

**Solución.** $\text{Gamma}(25,12)$, media $25/12=2{,}0833$.

**Ejercicio 2.3** ★★☆. Con la posterior $\text{Gamma}(132,62)$, calcula la probabilidad predictiva de que mañana no haya ninguna falla y compárala con la de una Poisson con $\lambda$ fija en la media posterior.

**Pista.** Con $k=0$, [(2.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-binneg) se reduce a $(\beta'/(\beta'+1))^{\alpha'}$.

**Solución.** $(62/63)^{132}=e^{132\log(62/63)}=e^{-2{,}112}=0{,}121$. La Poisson con $\lambda=2{,}1290$ da $e^{-2{,}129}=0{,}119$: un poco menos, porque no incluye la incertidumbre sobre $\lambda$.

**Ejercicio 2.4** ★★☆. En el ejemplo de la autonomía con $\sigma=0{,}9$ y la previa $N(12;\,0{,}3^2)$, ¿cuántas baterías hay que medir para que la desviación posterior de $\mu$ baje a 0,1 h?

**Pista.** La precisión posterior debe ser $1/0{,}1^2=100$.

**Solución.** $11{,}11+n/0{,}81\ge100$ da $n\ge0{,}81\cdot88{,}89=72$ baterías.

**Ejercicio 2.5** ★★☆. Demuestra que si $\lambda\sim\text{Gamma}(\alpha,\beta)$ con $\alpha>1$, entonces $E(1/\lambda)=\beta/(\alpha-1)$, y úsalo para la vida media de las 40 baterías con la posterior $\text{Gamma}(42;\,51\,254)$.

**Pista.** $\int_0^\infty\lambda^{-1}\frac{\beta^\alpha}{\Gamma(\alpha)}\lambda^{\alpha-1}e^{-\beta\lambda}d\lambda$ es la constante de una $\text{Gamma}(\alpha-1,\beta)$, salvo factores.

**Solución.** $E(1/\lambda)=\frac{\beta^\alpha}{\Gamma(\alpha)}\cdot\frac{\Gamma(\alpha-1)}{\beta^{\alpha-1}}=\frac\beta{\alpha-1}$, usando $\Gamma(\alpha)=(\alpha-1)\Gamma(\alpha-1)$. Para las baterías, $51\,254/41=1250{,}1$ horas.

**Ejercicio 2.6** ★★★. Demuestra que, bajo la posterior normal-gamma inversa, la predictiva de una batería nueva es $t_{2\alpha_n}\bigl(\mu_n,\sqrt{\beta_n(1+1/\kappa_n)/\alpha_n}\bigr)$, y calcula su intervalo del 95 % con las 20 baterías.

**Pista.** Dado $\sigma^2$, $\tilde y=\mu+\varepsilon$ con $\mu\mid\sigma^2\sim N(\mu_n,\sigma^2/\kappa_n)$ y $\varepsilon\sim N(0,\sigma^2)$ independientes. Después integra $\sigma^2$ como en el [Corolario 2.15](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-t).

**Solución.** Dado $\sigma^2$, $\tilde y\sim N(\mu_n,\sigma^2(1+1/\kappa_n))$. Esto tiene la forma de [(2.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#eq:bay02-nig) con $\kappa_n$ cambiado por $\kappa_n/(1+\kappa_n)$, así que la misma integral da $t_{2\alpha_n}(\mu_n,\sqrt{\beta_n(1+\kappa_n)/(\alpha_n\kappa_n)})$. Con los datos, escala $\sqrt{5{,}6154\cdot22/(12\cdot21)}=0{,}7002$, y el intervalo es $11{,}6619\pm2{,}0639\cdot0{,}7002=(10{,}217;\ 13{,}107)$ horas.

**Ejercicio 2.7** ★★★. El número de celdas que hay que probar hasta encontrar la primera defectuosa es geométrico: $P(N=k\mid p)=(1-p)^{k-1}p$, $k=1,2,\dots$. Escríbelo como familia exponencial, encuentra su conjugada con el [Teorema 2.18](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html#bay02-conj-exp) y da la posterior para $N_1,\dots,N_r$ observados.

**Pista.** $(1-p)^{k-1}p=\exp\{(k-1)\log(1-p)+\log p\}$.

**Solución.** $T(k)=k-1$, $\eta=\log(1-p)$, $A=-\log p$. La conjugada es $\exp\{\chi\log(1-p)+\nu\log p\}=p^\nu(1-p)^\chi$, una $\text{Beta}(\nu+1,\chi+1)$. Con previa $\text{Beta}(a,b)$, la posterior es $\text{Beta}\bigl(a+r,\ b+\sum_i(N_i-1)\bigr)$: se suman las defectuosas encontradas y las buenas que hubo antes de cada una, como en la binomial, de acuerdo con el principio de verosimilitud del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html).

**Ejercicio 2.8** ★★★. En la mezcla $0{,}8\,\text{Beta}(3,97)+0{,}2\,\text{Beta}(10,90)$ con 12 de 300, calcula el cociente de evidencias $m_1(y)/m_2(y)$ y comprueba los pesos posteriores 0,96 y 0,04.

**Pista.** El coeficiente binomial se cancela: $m_1/m_2=\frac{B(15,385)/B(3,97)}{B(22,378)/B(10,90)}$. Calcúlalo con `scipy.special.betaln`.

**Solución.** $\log(m_1/m_2)=[\text{betaln}(15,385)-\text{betaln}(3,97)]-[\text{betaln}(22,378)-\text{betaln}(10,90)]=1{,}79$, así que $m_1/m_2=6{,}0$. Los pesos son $\frac{0{,}8\cdot6{,}0}{0{,}8\cdot6{,}0+0{,}2}=0{,}96$ y $0{,}04$.

## Con la IA

### Prompt para la IA: Mi conjugada

```
Te voy a describir un dato que mido en mi trabajo (un conteo por día, una proporción, un tiempo hasta una falla, una medida continua) y lo que sé de antemano sobre él. Ayúdame a elegir el modelo, a ver si es familia exponencial, a encontrar su conjugada y a traducir lo que sé en hiperparámetros como pseudo-observaciones. Después, muéstrame la actualización con un ejemplo de números.
```

### Prompt para la IA: Revisa mi cuenta de la normal-gamma inversa

```
Te voy a pasar mi deducción de βₙ = β₀ + (n − 1)s²/2 + κ₀n(ȳ − μ₀)²/(2κₙ) completando el cuadrado. Revisa la identidad de los dos cuadrados en μ y el paso a la t marginal. Señala el primer error sin darme la deducción completa.
```

## La idea clave

Una familia de previas es conjugada si la posterior queda en la misma familia; entonces la inferencia se reduce a sumar los datos a los hiperparámetros. La beta suma defectuosas y buenas; la gamma suma conteos y días, o fallas y horas; la normal suma precisiones y promedia las medias con ellas; la normal-gamma inversa hace lo mismo con la media y la varianza a la vez y deja una $t$ de Student para la media. Todo viene de la familia exponencial: su conjugada copia la forma de la verosimilitud y la actualización suma el estadístico suficiente. Cuando la creencia tiene varias modas, una mezcla de conjugadas sigue teniendo fórmula, con pesos que premian a la componente que mejor predijo. **Con una previa conjugada, actualizar es sumar: los datos se suman a los parámetros de la previa.**

## Pruébate

### Pruébate

- **¿Qué significa que la beta sea conjugada de la binomial?**
  Respuesta: Que con previa beta y datos binomiales la posterior vuelve a ser beta, cualquiera que sea el dato.
- **¿Qué representa $a+b$ en una previa $\text{Beta}(a,b)$?**
  Respuesta: El número de celdas ficticias que vale la previa, su peso frente a las $n$ reales.
- **En la gamma-Poisson, ¿qué parámetro cambia con los conteos y cuál solo con el número de días?**
  Respuesta: La forma suma los conteos; la tasa suma el número de días.
- **¿Por qué la predictiva de mañana es binomial negativa y no Poisson?**
  Respuesta: Porque promedia Poisson con distintas tasas, pesadas por la posterior gamma, y eso agrega varianza.
- **En la normal-normal, ¿qué se suma y qué se promedia?**
  Respuesta: Se suman las precisiones y se promedian las medias, pesadas por sus precisiones.
- **¿De dónde sale la $t$ de la normal-gamma inversa?**
  Respuesta: De integrar la varianza desconocida: es una mezcla de normales con varianza gamma inversa.
- **En una mezcla de conjugadas, ¿qué hace que un peso suba?**
  Respuesta: Que esa componente haya predicho mejor los datos, es decir, que tenga mayor evidencia.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Por qué la predictiva de un tiempo exponencial con previa gamma es una distribución de Lomax (Pareto de tipo II), y qué colas tiene?
   Pista: busca «Lomax distribution gamma mixture of exponentials».
2. ¿Qué es la distribución de Wishart inversa y por qué es la conjugada de la matriz de covarianza de una normal multivariante?
   Pista: busca «inverse Wishart conjugate prior covariance matrix».
3. ¿Qué dice el teorema de Pitman, Koopman y Darmois sobre los modelos con estadístico suficiente de dimensión fija?
   Pista: busca «Pitman–Koopman–Darmois theorem sufficient statistic».
4. ¿Qué es el muestreo de Thompson (*Thompson sampling*) y por qué la conjugación beta-binomial lo vuelve tan barato?
   Pista: busca «Thompson sampling Beta Bernoulli bandit».
5. ¿Qué condición exacta piden Diaconis e Ylvisaker para que la media posterior sea lineal en los datos?
   Pista: busca «Diaconis Ylvisaker 1979 conjugate priors for exponential families».

## Para saber más

### Para saber más

- [Conjugate prior](https://en.wikipedia.org/wiki/Conjugate_prior) · definición y la tabla completa de pares conjugados, en inglés
- [Exponential family](https://en.wikipedia.org/wiki/Exponential_family) · la familia exponencial, sus parámetros naturales y su conjugada, en inglés
- [Normal-inverse-gamma distribution](https://en.wikipedia.org/wiki/Normal-inverse-gamma_distribution) · la previa conjugada de la normal con media y varianza desconocidas, en inglés
- [A Compendium of Conjugate Priors](https://www.johndcook.com/CompendiumOfConjugatePriors.pdf) · el compendio de Daniel Fink, con las fórmulas de cada par, en inglés
- [Conjugate Bayesian analysis of the Gaussian distribution](https://www.cs.ubc.ca/~murphyk/Papers/bayesGauss.pdf) · las cuentas de la normal, paso a paso, de Kevin Murphy, en inglés
- [SymPy stats](https://docs.sympy.org/latest/modules/stats.html) · el módulo de probabilidad simbólica de SymPy, en inglés
- [scipy.stats.nbinom](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.nbinom.html) · la binomial negativa en SciPy, en inglés

---

# Elegir la previa: informativas, no informativas y de referencia

*Un ingeniero de la fábrica dice: «lo típico es 3 % de celdas defectuosas, y casi seguro está entre 1 % y 6 %». Esa frase cabe en una Beta(3,684; 116,65). Otro analista prefiere «no suponer nada» y usa la uniforme, que en la escala del logaritmo de las odds deja de ser plana. Este capítulo enseña a traducir la opinión de un experto en parámetros, a construir la previa de Jeffreys, que no depende de cómo se escriba el parámetro, a reconocer cuándo una previa impropia da una posterior que no existe, a usar previas débilmente informativas revisadas con su predictiva y a medir cuánto cambia la conclusión si se cambia la previa: con 12 defectuosas en 300, la regla de alarma de la fábrica se dispara con dos de cinco previas razonables.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) puso la previa en la fórmula y el [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) mostró que, si es conjugada, actualizar es sumar. Falta la pregunta incómoda: **¿de dónde sale la previa?** Este capítulo da cuatro respuestas, de la más informativa a la menos, y una regla que vale para todas: la previa se declara, se justifica y se pone a prueba.

## Previas informativas: elicitar a un experto y traducirlo a parámetros

> **Imagínalo así.** Antes de cotizar una reparación, un mecánico con veinte años de oficio dice: «este repuesto dura unos tres años; casi nunca menos de uno ni más de seis». No tiene una base de datos, pero sabe mucho. Tirar esa frase a la basura para «ser objetivos» es desperdiciar información; creerla sin preguntar es otra forma de error. Lo sensato es escribirla como una distribución, ver qué predice y compararla con los datos cuando lleguen.

**Observación 3.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio de Inferencia estadística, probó seis lotes de 50 celdas con 2, 1, 3, 1, 2 y 3 defectuosas: 12 de 300. Su previa de trabajo es $\text{Beta}(3,97)$, «la experiencia dice 3 %, con el peso de 100 celdas», que da la posterior $\text{Beta}(15,385)$ ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Las 60 fallas diarias de la línea suman 127 ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 3.2** (elicitación). **Elicitar** una previa (*prior elicitation*) es obtener de una o varias personas que conocen el problema afirmaciones sobre cantidades observables o interpretables (un valor típico, un rango plausible, la probabilidad de superar un umbral) y elegir una distribución $\pi(\theta)$ de una familia dada cuyas características coincidan con esas afirmaciones.

Hay tres traducciones comunes para una proporción $p$ con previa $\text{Beta}(a,b)$, de media $a/(a+b)$:

1. **Pseudo-observaciones.** «3 %, con el peso de 100 celdas» es $a+b=100$ y $a/(a+b)=0{,}03$: la $\text{Beta}(3,97)$ de la fábrica. Es la lectura del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html): la previa vale como 3 defectuosas en 100 celdas ya vistas.
2. **Momentos.** Si el experto da una media $m$ y una desviación típica $s$, se resuelve $m=a/(a+b)$ y $s^2=m(1-m)/(a+b+1)$. Con $m=0{,}03$ y $s=0{,}0125$ sale $a+b=m(1-m)/s^2-1=185{,}2$ y $\text{Beta}(5{,}557;\,179{,}68)$.
3. **Cuantiles.** Las personas responden mejor a «¿entre qué valores está, casi seguro?» que a «¿cuál es la desviación típica?». Se buscan $a$ y $b$ tales que los cuantiles de la beta coincidan con los extremos del rango.

**Ejemplo 3.3** (típico 3 %, casi seguro entre 1 % y 6 %). Un ingeniero de la línea dice: «lo típico es 3 %; casi seguro (90 %) está entre 1 % y 6 %». Se buscan $a,b$ con $F_{a,b}(0{,}01)=0{,}05$ y $F_{a,b}(0{,}06)=0{,}95$, donde $F_{a,b}$ es la función de distribución de la beta. No hay fórmula cerrada: se minimiza la distancia entre los cuantiles pedidos y los de la beta, por ejemplo con Nelder-Mead sobre $(\log a,\log b)$, y sale

$$
\pi(p)=\text{Beta}(3{,}684;\ 116{,}65),\qquad\text{media }0{,}0306,\quad\text{mediana }0{,}0280,\quad\text{moda }0{,}0227 .
$$

Su peso, $a+b=120{,}3$, es parecido al de la previa de la fábrica, y deja exactamente 0,90 entre 1 % y 6 % (la $\text{Beta}(3,97)$ deja 0,86). El valor típico, 3 %, no entró en el ajuste: sirve de **comprobación**. Cae en el cuantil 0,55 de la beta elicitada, cerca de la mediana, así que la opinión es coherente. Si hubiera caído en el cuantil 0,9, el rango y el típico contarían historias distintas y habría que volver a preguntar.

Dos de tres datos se usan para ajustar y el tercero para comprobar: es la regla general de la elicitación, que siempre pide **más afirmaciones que parámetros**. Los protocolos formales, como SHELF (*Sheffield Elicitation Framework*, marco de elicitación de Sheffield), agregan otras dos: preguntar a varias personas por separado y luego discutir, y mostrarles las consecuencias de su previa, por ejemplo cuántas defectuosas predice para el próximo lote, para que la corrijan.

*Diagrama: **La previa elicitada.** La Beta(3,684; 116,65) con el 90 % sombreado entre 1 % y 6 %, los cuantiles 0,05 y 0,95 marcados y el valor típico 3 % en una línea punteada, que cae en su cuantil 0,55. Con línea discontinua, la Beta(3, 97) de la fábrica, casi igual.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-2))

> **Laboratorio interactivo: Elicitación: da un valor típico y un rango plausible para la tasa de falla y mira la beta que traduce tu opinión, con sus cuantiles marcados**
>
> Mueve el valor típico, los dos extremos del rango y lo que significa «casi seguro» (de 50 % a 98 %). El laboratorio ajusta la beta cuyos cuantiles coinciden con el rango (Nelder-Mead sobre los logaritmos de $a$ y $b$) y la dibuja con el rango sombreado; la lectura da la beta, su media, mediana y moda, su peso $a+b$, la probabilidad de un lote de 50 sin defectuosas y en qué cuantil cae tu valor típico. Prueba «típico 2 %, entre 1 % y 10 %» y mira la advertencia.
>
> La beta se ajusta con los dos extremos del rango, que se vuelven sus cuantiles (con 90 %, el 5 % y el 95 %). El valor típico no entra en el ajuste: sirve para comprobar que tu opinión es coherente. Si queda lejos de la mediana, revisa el rango o el típico.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-3

*Diagrama: **Cómo elegir la previa.** Si hay conocimiento previo confiable, se elicita, se traduce a parámetros y se revisa con la previa predictiva, volviendo a elicitar si predice datos absurdos. Si no lo hay, una previa de referencia (Jeffreys) cuando se necesita invariancia, o una débilmente informativa. Con una impropia, se comprueba que la posterior sea propia. Todos los caminos terminan en el análisis de sensibilidad y en declarar la previa en el informe.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-1))

## La previa uniforme y su falta de invariancia ante reparametrizaciones

Cuando no se sabe nada, la tentación es repartir la probabilidad por igual: el **principio de razón insuficiente** (*principle of insufficient reason*) de Bayes y de Laplace, que para $p$ da la $\text{Beta}(1,1)$. El problema es que «por igual» depende de cómo se escriba el parámetro.

**Proposición 3.4** (cambio de variable de una previa). Sea $\theta$ con densidad previa $\pi_\theta$ y $\varphi=h(\theta)$ con $h$ estrictamente monótona y derivable, de inversa $g$. Entonces $\varphi$ tiene densidad

$$
\pi_\varphi(\varphi)=\pi_\theta\bigl(g(\varphi)\bigr)\,\bigl|g'(\varphi)\bigr| .\tag{3.1}
$$

**Demostración · [Proposición 3.4](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-cambio).** Si $h$ es creciente, $P(\varphi\le c)=P(\theta\le g(c))=\int_{-\infty}^{g(c)}\pi_\theta(t)\,dt$, y derivando en $c$ con la regla de la cadena queda $\pi_\theta(g(c))\,g'(c)$. Si es decreciente, $P(\varphi\le c)=P(\theta\ge g(c))$ y la derivada es $-\pi_\theta(g(c))\,g'(c)$, positiva porque $g'<0$. En los dos casos es [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio). $\blacksquare$

∎

**Ejemplo 3.5** (la uniforme en p, vista en log-odds). Sea $\varphi=\log\frac{p}{1-p}$, el logaritmo de la razón de odds o **logit** (*log-odds*), la escala natural de la regresión logística. Su inversa es $p=g(\varphi)=1/(1+e^{-\varphi})$, con $g'(\varphi)=p(1-p)$. Si $p\sim U(0,1)$, por [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio)

$$
\pi_\varphi(\varphi)=\frac{e^{\varphi}}{(1+e^{\varphi})^2},
$$

la densidad logística: un pico en $\varphi=0$, con 0,46 de probabilidad entre $-1$ y $1$. Al revés, si se pone una uniforme en $\varphi$ entre $-L$ y $L$, la densidad de $p$ es $\frac{1}{2L}\cdot\frac{1}{p(1-p)}$ en $[g(-L),g(L)]$, que se amontona cerca de 0 y de 1: con $L=5$ deja 0,08 de la probabilidad fuera de $(0{,}01;\,0{,}99)$ y con $L=10$, 0,54. Cuando $L\to\infty$, la uniforme en $\varphi$ tiende a la previa impropia $\pi(p)\propto 1/(p(1-p))$, la $\text{Beta}(0,0)$ de la última sección.

La conclusión es incómoda: «no sé nada sobre $p$» y «no sé nada sobre el logit de $p$» son previas distintas, y no hay una sola manera de no saber. Hacía falta una regla que diera **la misma** previa en cualquier escala.

*Diagrama: **La previa uniforme deformada por un cambio de variable.** Arriba, la uniforme en p vista en la escala del logit: se vuelve la logística, con 0,46 de probabilidad entre −1 y 1. Abajo, la uniforme en φ entre −5 y 5 vista en la escala de p: se amontona en 0 y en 1.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-3))

> **Laboratorio interactivo: Uniforme en p frente a uniforme en log-odds: transforma la previa y mira que deja de ser plana**
>
> Elige la previa de partida (uniforme en $p$, uniforme en $\varphi$ entre $-L$ y $L$, Jeffreys o la de la fábrica) y mira 4000 muestras con semilla dibujadas en las dos escalas, cada una con su densidad exacta. La lectura cuenta qué fracción cae cerca de 0 o de 1 en $p$ y entre $-1$ y $1$ en $\varphi$. Lleva $L$ a 12: ¿cuánto queda de «no sé nada»?
>
> Arriba, la previa en la escala de p; abajo, la misma previa en la escala de φ = log(p/(1−p)). Las 4000 muestras son las mismas: cada una se dibuja en las dos escalas. Lleva L a 12 y mira dónde quedan las muestras en la escala de p.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-1

## La previa de Jeffreys: invariancia a partir de la información de Fisher (demostración)

Harold Jeffreys (1946) encontró una regla invariante usando una cantidad que ya se transforma bien: la **información de Fisher** (*Fisher information*), $I(\theta)=-E_\theta\bigl[\partial^2_\theta\log p(Y\mid\theta)\bigr]$, que se estudió en [Inferencia estadística](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html). Mide cuánto informa un dato sobre $\theta$ cerca de cada valor.

**Definición 3.6** (previa de Jeffreys). La **previa de Jeffreys** (*Jeffreys prior*) de un modelo regular $p(y\mid\theta)$ es

$$
\pi_J(\theta)\ \propto\ \sqrt{I(\theta)},\qquad\text{y en varias dimensiones}\qquad \pi_J(\theta)\ \propto\ \sqrt{\det I(\theta)} .\tag{3.2}
$$

**Teorema 3.7** (invariancia de la previa de Jeffreys). Sea $\varphi=h(\theta)$ una reparametrización estrictamente monótona y derivable, de inversa $g$. La previa de Jeffreys calculada con el modelo escrito en $\varphi$ coincide con la que se obtiene al transformar $\pi_J(\theta)$ con [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio):

$$
\sqrt{I_\varphi(\varphi)}=\sqrt{I_\theta\bigl(g(\varphi)\bigr)}\,\bigl|g'(\varphi)\bigr| .
$$

**Demostración · [Teorema 3.7](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-invariancia).** La idea es que la información de Fisher se transforma con el cuadrado de la derivada, y su raíz con el valor absoluto de la derivada, que es justo lo que pide el cambio de variable. El modelo en $\varphi$ es $p(y\mid g(\varphi))$, y su función *score* (puntaje), por la regla de la cadena, es $\partial_\varphi\log p(y\mid g(\varphi))=\partial_\theta\log p(y\mid\theta)\big|_{\theta=g(\varphi)}\cdot g'(\varphi)$. La información es la varianza del *score* (o la esperanza de su cuadrado, porque su media es cero):

$$
I_\varphi(\varphi)=E\Bigl[\bigl(\partial_\theta\log p(Y\mid\theta)\bigr)^2\Bigr]_{\theta=g(\varphi)}\,g'(\varphi)^2=I_\theta\bigl(g(\varphi)\bigr)\,g'(\varphi)^2 .
$$

Tomando la raíz, $\sqrt{I_\varphi(\varphi)}=\sqrt{I_\theta(g(\varphi))}\,|g'(\varphi)|$, que es [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio) aplicada a $\pi_\theta=\sqrt{I_\theta}$. En varias dimensiones, con $J$ la matriz jacobiana de $g$, el *score* se transforma con $J^\top$, la información queda $J^\top I_\theta J$ y $\sqrt{\det(J^\top I_\theta J)}=\sqrt{\det I_\theta}\,|\det J|$. $\blacksquare$

∎

**Ejemplo 3.8** (Jeffreys para la binomial y la Poisson). **Binomial.** Con $\log p(y\mid p)=y\log p+(n-y)\log(1-p)+c$, la segunda derivada es $-y/p^2-(n-y)/(1-p)^2$, y con $E(y)=np$,

$$
I(p)=\frac{n}{p}+\frac{n}{1-p}=\frac{n}{p(1-p)},\qquad \pi_J(p)\propto p^{-1/2}(1-p)^{-1/2}=\text{Beta}\bigl(\tfrac12,\tfrac12\bigr).
$$

Es propia y tiene forma de U: un dato cerca de 0 o de 1 informa mucho ($I(p)\to\infty$), y la previa pone allí más peso: 0,29 de probabilidad en $p<0{,}05$ o $p>0{,}95$, contra 0,10 de la uniforme. Con los seis lotes da la posterior $\text{Beta}(12{,}5;\,288{,}5)$, de media 0,0415 e intervalo de colas (0,0220; 0,0667).

**Poisson.** Con $n$ días y suma $s$, la segunda derivada es $-s/\lambda^2$ y $E(s)=n\lambda$, así que $I(\lambda)=n/\lambda$ y $\pi_J(\lambda)\propto\lambda^{-1/2}$, **impropia**: su integral en $(0,\infty)$ es infinita. Aun así, con las 127 fallas en 60 días la posterior es $\text{Gamma}(127{,}5;\,60)$, de media 2,1250 y colas (1,7722; 2,5094).

*Diagrama: **Información de Fisher y previa de Jeffreys para la binomial.** Izquierda, la información de una celda, $1/(p(1-p))$, mínima en 0,5 y sin límite en los extremos. Derecha, su raíz: la Beta(½, ½) en forma de U frente a la uniforme, con 0,29 de probabilidad en las colas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-4))

*Diagrama: **Por qué la previa de Jeffreys es invariante.** Dos caminos de θ a φ: sacar la raíz de la información y transformar la densidad, o reparametrizar el modelo y sacar la raíz de su información. Los dos llegan a $\sqrt{I(\theta)}\,|d\theta/d\varphi|$. Con la uniforme, el primer camino deforma la previa y el segundo no.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-5))

*Diagrama: **Previas de Jeffreys de los modelos del curso.** Para cada modelo, su información, su previa de Jeffreys y si la posterior es propia: la binomial da la Beta(½, ½); la Poisson, $\lambda^{-1/2}$; la exponencial, $1/\lambda$; la normal, una constante para la media y $1/\sigma$ para la desviación. Para media y desviación juntas, la regla del determinante da $1/\sigma^2$, y la de referencia, $1/\sigma$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-6))

**Observación 3.9** (Jeffreys y la regla de parada). La previa de Jeffreys depende del modelo de muestreo, no solo de la verosimilitud. En el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) un inspector probó 60 celdas fijas y otro probó hasta la 3.ª defectuosa; las verosimilitudes son proporcionales. Con $n$ fijo, Jeffreys es $\text{Beta}(\frac12,\frac12)$; contando celdas hasta la $r$-ésima defectuosa, $E(N)=r/p$ e $I(p)=r/(p^2(1-p))$, y Jeffreys es $\propto p^{-1}(1-p)^{-1/2}$. Las posteriores salen $\text{Beta}(3{,}5;\,57{,}5)$ y $\text{Beta}(3;\,57{,}5)$, de medias 0,0574 y 0,0496: la previa de Jeffreys viola el principio de verosimilitud que el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) defendió. Es el precio de construir la previa mirando el experimento.

### Práctica (en la terminal): La previa de Jeffreys desde la información de Fisher, en R y en Python

Vas a derivar la información de Fisher de la binomial y de la Poisson con un programa, comprobar las fórmulas y comparar las posteriores de Jeffreys con las de la uniforme en los datos de la fábrica. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. En R. El guion usa solo R base (`D()` deriva expresiones), así que corre en R instalado o en webR, en el navegador y sin instalar nada (https://webr.r-wasm.org/latest/): pégalo en la consola. Con R instalado, guárdalo como `jeffreys.R` y córrelo con `Rscript jeffreys.R`.

```
# La previa de Jeffreys de la binomial y de la Poisson, desde la información de Fisher (R base)
ll_b <- expression(y * log(p) + (n - y) * log(1 - p))   # binomial, sin la constante
d2_b <- D(D(ll_b, "p"), "p")
print(d2_b)
info_b <- function(p, n) -eval(d2_b, list(p = p, n = n, y = n * p))   # E[y] = n p
p <- c(0.05, 0.25, 0.5, 0.75, 0.95)
print(data.frame(p = p, I = info_b(p, 1), formula = 1 / (p * (1 - p))))

ll_p <- expression(s * log(lambda) - n * lambda)          # Poisson: n días, suma s
d2_p <- D(D(ll_p, "lambda"), "lambda")
print(d2_p)
info_p <- function(lambda, n) -eval(d2_p, list(lambda = lambda, n = n, s = n * lambda))
lam <- c(0.5, 1, 2, 4)
print(data.frame(lambda = lam, I = info_p(lam, 1), formula = 1 / lam))

# Con los datos de la fábrica: 12 defectuosas en 300 y 127 fallas en 60 días
y <- 12; n <- 300; s <- 127; m <- 60
for (pr in list(c(0.5, 0.5), c(1, 1))) {
  a <- pr[1] + y; b <- pr[2] + n - y
  cat(sprintf("lotes, previa Beta(%.1f, %.1f): Beta(%.1f, %.1f) media %.4f 95%% (%.4f; %.4f)\n",
              pr[1], pr[2], a, b, a / (a + b), qbeta(0.025, a, b), qbeta(0.975, a, b)))
}
for (a0 in c(0.5, 1)) {
  cat(sprintf("fallas, previa lambda^(%.1f): Gamma(%.1f, %d) media %.4f 95%% (%.4f; %.4f)\n",
              a0 - 1, a0 + s, m, (a0 + s) / m, qgamma(0.025, a0 + s, m), qgamma(0.975, a0 + s, m)))
}
cat("P(p < 0,05 o p > 0,95) con Jeffreys:", round(2 * pbeta(0.05, 0.5, 0.5), 4), "; con la uniforme: 0,1\n")
curve(dbeta(x, 0.5, 0.5), 0.001, 0.999, ylim = c(0, 5), xlab = "p", ylab = "densidad previa")
abline(h = 1, lty = 2)
```

2. En Python, con SymPy, guarda este programa como `jeffreys.py` en la carpeta.

```
"""La previa de Jeffreys de la binomial y de la Poisson, desde la información de Fisher.

Uso: python jeffreys.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import sympy as sp
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from celdas import cargar

p, lam = sp.symbols("p lambda", positive=True)
y, n = sp.symbols("y n", positive=True)

# Binomial: log-verosimilitud de y defectuosas en n celdas (sin la constante)
ll_b = y * sp.log(p) + (n - y) * sp.log(1 - p)
d2 = sp.diff(ll_b, p, 2)
I_b = sp.simplify(-d2.subs(y, n * p))           # E[y] = n p: la segunda derivada es lineal en y
print("Binomial: segunda derivada de log L =", sp.simplify(d2))
print("  I(p) =", I_b, " igual a n/(p(1-p)):", sp.simplify(I_b - n / (p * (1 - p))) == 0)
jef = sp.sqrt(n / (p * (1 - p)) / n)
print("  Jeffreys proporcional a sqrt(I(p)/n) =", jef, "  -> la Beta(1/2, 1/2)")

# Poisson: n días con suma s de fallas
s = sp.symbols("s", positive=True)
ll_p = s * sp.log(lam) - n * lam
d2p = sp.diff(ll_p, lam, 2)
I_p = sp.simplify(-d2p.subs(s, n * lam))          # E[s] = n λ
print("Poisson: segunda derivada de log L =", d2p)
print("  I(lambda) =", I_p, "  Jeffreys proporcional a", sp.sqrt(I_p / n))

# Con los datos de la fábrica: lotes (12 de 300) y fallas (127 en 60 días)
L = cargar("lotes")
yy, nn = int(L.defectuosas.sum()), int(L.celdas.sum())
for nombre, (a0, b0) in {"Jeffreys Beta(1/2, 1/2)": (0.5, 0.5), "uniforme Beta(1, 1)": (1, 1)}.items():
    d = stats.beta(a0 + yy, b0 + nn - yy)
    print(f"lotes, {nombre}: Beta({a0 + yy}, {b0 + nn - yy}) media {d.mean():.4f} "
          f"95 % ({d.ppf(0.025):.4f}; {d.ppf(0.975):.4f})")
F = cargar("fallas")
ss, m = int(F.fallas.sum()), len(F)
for nombre, a0 in {"Jeffreys lambda^(-1/2)": 0.5, "plana": 1.0}.items():
    d = stats.gamma(a0 + ss, scale=1 / m)
    print(f"fallas, {nombre}: Gamma({a0 + ss}, {m}) media {d.mean():.4f} "
          f"95 % ({d.ppf(0.025):.4f}; {d.ppf(0.975):.4f})")

# Gráfica: las dos previas de la binomial y cuánto pesan los extremos
x = np.linspace(0.001, 0.999, 999)
plt.plot(x, stats.beta(0.5, 0.5).pdf(x), label="Jeffreys Beta(½, ½)")
plt.plot(x, np.ones_like(x), "--", label="uniforme Beta(1, 1)")
plt.ylim(0, 5)
plt.xlabel("p")
plt.ylabel("densidad previa")
plt.legend()
print("P(p < 0,05 o p > 0,95): Jeffreys", round(2 * stats.beta(0.5, 0.5).cdf(0.05), 4), " uniforme 0,1")
plt.title("Jeffreys pesa más los extremos, donde un dato informa más")
plt.savefig("jeffreys.png", dpi=120)
plt.show()
```

3. Ejecútalo:

```
python jeffreys.py
```

**Qué observar:** R y SymPy escriben la misma segunda derivada, y al reemplazar $y$ por su media $np$ (o $s$ por $n\lambda$) la tabla de R coincide con $1/(p(1-p))$ y $1/\lambda$ en cada punto: 4 en $p=0{,}5$ y 21,05 en $p=0{,}05$. La raíz de $1/(p(1-p))$ es la $\text{Beta}(\frac12,\frac12)$, que pesa más los extremos: 0,2871 de probabilidad en $p<0{,}05$ o $p>0{,}95$ contra 0,1 de la uniforme. Con los datos de la fábrica, Jeffreys da $\text{Beta}(12{,}5;\,288{,}5)$, media 0,0415 e intervalo (0,0220; 0,0667), y la uniforme $\text{Beta}(13,289)$, media 0,0430 e intervalo (0,0232; 0,0686); en las fallas, $\text{Gamma}(127{,}5;\,60)$ con media 2,1250 contra 2,1333 con la plana. Con 300 celdas y 60 días, la diferencia entre las dos previas «no informativas» ya está en la tercera cifra. El guion de Python tarda unos 3 segundos; el de R, uno.

## Previas impropias y cuándo la posterior sigue siendo propia

La Poisson ya mostró que la regla de Jeffreys puede dar una «densidad» de área infinita. Se usan a menudo, y a veces funcionan.

**Definición 3.10** (previa impropia). Una **previa impropia** (*improper prior*) es una función $\pi(\theta)\ge0$ con $\int\pi(\theta)\,d\theta=\infty$. La **posterior formal** es $\pi(\theta\mid y)=p(y\mid\theta)\pi(\theta)/m(y)$, y es **propia** si $m(y)=\int p(y\mid\theta)\pi(\theta)\,d\theta<\infty$.

Una previa impropia no es una distribución de probabilidad: no se puede muestrear, no tiene previa predictiva y no sirve para la verosimilitud marginal ni para el factor de Bayes del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html), porque $m(y)$ queda definida solo hasta una constante arbitraria. Se justifica como límite de previas propias cada vez más planas, y solo si la posterior existe.

**Proposición 3.11** (la previa de Haldane en la binomial). Con $y$ éxitos en $n$ ensayos y la previa impropia de Haldane $\pi(p)\propto p^{-1}(1-p)^{-1}$, la $\text{Beta}(0,0)$, la posterior es propia si y solo si $0<y<n$, y entonces es $\text{Beta}(y,\,n-y)$, de media $y/n$.

**Demostración · [Proposición 3.11](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-haldane).** La posterior formal es proporcional a $p^{y-1}(1-p)^{n-y-1}$. Si $y\ge1$ y $n-y\ge1$, los dos exponentes son mayores que $-1$ y la integral en $(0,1)$ es la función beta $B(y,n-y)<\infty$. Si $y=0$, cerca de $0$ el integrando es $p^{-1}(1-p)^{n-1}\ge p^{-1}2^{-(n-1)}$ en $(0,\frac12)$, y $\int_\varepsilon^{1/2}p^{-1}\,dp=\log\frac{1}{2\varepsilon}\to\infty$ cuando $\varepsilon\to0$; si $y=n$, lo mismo cerca de 1. $\blacksquare$

∎

**Proposición 3.12** (la Poisson con π(λ) ∝ 1/λ). Con $n\ge1$ conteos Poisson de suma $s$ y $\pi(\lambda)\propto\lambda^{-1}$, la posterior es propia si y solo si $s>0$, y entonces es $\text{Gamma}(s,\,n)$, de media $\bar y$.

**Demostración · [Proposición 3.12](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-poisson-impropia).** La posterior formal es $\lambda^{s-1}e^{-n\lambda}$. En el infinito, la exponencial hace la cola integrable siempre. Cerca de 0, $e^{-n\lambda}\ge e^{-n}$ en $(0,1)$, así que la integral converge si y solo si $\int_0^1\lambda^{s-1}d\lambda<\infty$, es decir, si $s-1>-1$. Con $s\ge1$, $\int_0^\infty\lambda^{s-1}e^{-n\lambda}d\lambda=\Gamma(s)/n^s$. $\blacksquare$

∎

**Ejemplo 3.13** (la planta 3, con cero defectuosas en tres celdas). De las veinte plantas de la fábrica, la planta 3 probó solo 3 celdas y ninguna salió defectuosa. Con la previa de Haldane, la posterior es proporcional a $(1-p)^2/p$ y **no existe**: el área crece como $\log(1/\varepsilon)$. Con Jeffreys sí existe, $\text{Beta}(0{,}5;\,3{,}5)$, pero su media es 0,125, tres veces la tasa de cualquier planta de la red. Con la previa de la fábrica sale $\text{Beta}(3,100)$, de media 0,0291. Con tres celdas, la respuesta la pone casi toda la previa, y conviene que sea una que sepa algo: es lo que hará el modelo jerárquico del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), que aprende la previa de las otras diecinueve plantas.

Las impropias son peligrosas sobre todo cuando el modelo es grande: en un modelo jerárquico, una previa plana sobre una varianza puede dar una posterior impropia sin que ningún mensaje lo avise, y un muestreador de Monte Carlo por cadenas de Markov (*Markov chain Monte Carlo*, MCMC) devolverá muestras que parecen razonables de una distribución que no existe.

*Diagrama: **Cuándo la previa de Haldane da una posterior propia.** Izquierda, previa por verosimilitud con el lote 1 (2 de 50), una campana, y con la planta 3 (0 de 3), que se dispara en 0 como $1/p$. Derecha, el área desde ε: con el lote 1 se estabiliza; con la planta 3 crece como $\log(1/\varepsilon)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-7))

> **Laboratorio interactivo: Contraejemplo explorable: con una previa impropia, cambia el modelo y el número de datos y mira cuándo la posterior deja de tener área finita**
>
> Elige el modelo (binomial con Beta(0, 0), Poisson con $1/\lambda$ o con $1/\lambda^2$) y mueve el tamaño de la muestra y el conteo. La gráfica de arriba dibuja previa por verosimilitud; la de abajo, el área desde ε, cuando ε baja de $10^{-1}$ a $10^{-12}$. La lectura dice si la posterior es propia, cuál es, y cuánto creció el área de $10^{-6}$ a $10^{-12}$. Los botones cargan la planta 3 y el lote 1.
>
> Arriba, previa por verosimilitud. Abajo, el área desde ε (y hasta 1 − ε en la binomial) con ε cada vez más chico, en escala logarítmica. Si la curva de abajo se aplana, el área es finita y la posterior existe; si sube como una recta, el área es infinita.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-4

## Previas de referencia y previas débilmente informativas

José Bernardo (1979) propuso otra regla: la **previa de referencia** (*reference prior*) es la que maximiza, cuando el número de datos crece, la divergencia de Kullback-Leibler esperada entre la previa y la posterior ([Teoría de la información](https://aaramirez.github.io/teoria-de-la-informacion/03-informacion-mutua-y-divergencia.html)): la que deja que los datos digan lo más posible. En modelos regulares de un parámetro coincide con la de Jeffreys. Con varios parámetros se calcula por etapas, ordenando los parámetros por interés, y corrige casos donde Jeffreys falla: para la normal con media y desviación desconocidas da $\pi(\mu,\sigma)\propto1/\sigma$, no $1/\sigma^2$, y con ella el intervalo creíble para $\mu$ coincide con el intervalo $t$ clásico.

La práctica moderna, sobre todo en modelos con muchos parámetros, tomó otro camino: la **previa débilmente informativa** (*weakly informative prior*). No pretende representar ignorancia ni toda la opinión de un experto: solo descarta valores **absurdos** y fija la **escala**. Gelman y coautores (2008) propusieron una Cauchy centrada en 0 y de escala 2,5 para los coeficientes de una regresión logística con las variables reescaladas, y las recomendaciones del equipo de Stan van por ahí.

La herramienta para decidir si una previa es absurda es la **previa predictiva** del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html): simular datos de la previa y preguntarle a alguien que conozca el problema si le parecen posibles. Es una **comprobación predictiva previa** (*prior predictive check*).

**Ejemplo 3.14** (lo que predice cada previa sobre el próximo lote). Con la previa de la fábrica, la previa predictiva de las defectuosas en un lote de 50 es la beta-binomial: 0, 1, 2 y 3 defectuosas con probabilidades 0,290, 0,298, 0,202 y 0,112, y 10 o más con 0,0003. Con la uniforme, cada valor de 0 a 50 tiene probabilidad $1/51$: la uniforme cree que con probabilidad 0,49 un lote tendría **más de 25** defectuosas. Ningún ingeniero de la planta firmaría eso; con Jeffreys, 0,49 también. Que esas dos previas lleguen a posteriores razonables con 300 celdas no quiere decir que fueran razonables antes.

En la regresión logística del banco de pruebas del [cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html), el logit de la probabilidad de falla es $\beta x$, con la temperatura $x$ estandarizada. Una previa «vaga» $\beta\sim N(0,10^2)$ parece inofensiva, pero a una desviación típica de temperatura su previa predictiva pone 64,6 % de las probabilidades de falla por debajo de 0,01 o por encima de 0,99: cree que una celda casi seguro falla o casi seguro no falla. Con $N(0;\,1{,}5^2)$ esa fracción baja a 0,2 % y el 85,7 % queda entre 0,1 y 0,9. La previa ancha no era «no informativa»: era informativa y equivocada.

*Diagrama: **Previa predictiva de un lote de 50 celdas.** Barras moradas con la previa de la fábrica, concentradas en 0, 1 y 2 defectuosas; barras azules planas con la uniforme, $1/51$ cada una de 0 a 50. La uniforme predice más de 25 defectuosas con probabilidad 0,49.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-8))

*Diagrama: **Escalera de previas.** De la menos a la más informativa: impropia plana, Jeffreys o de referencia, débilmente informativa, informativa (la Beta(3, 97), peso de 100 celdas) y terca (Beta(30, 970), peso de 1000). Más allá, la que vale cero en una región, que ningún dato mueve.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-9))

> **Laboratorio interactivo: Previa débilmente informativa: compara una normal muy ancha y una moderada sobre un coeficiente logístico y mira la previa predictiva de las probabilidades amontonarse en 0 y 1 con la ancha**
>
> Mueve la desviación de la previa ancha ($s_1$, 10 de entrada) y la de la moderada ($s_2$, 1,5), y la temperatura a la que se mira la celda, en desviaciones típicas. Cada panel dibuja el histograma de 4000 probabilidades simuladas con semilla junto a su densidad exacta, $\phi(\operatorname{logit}p/s)/(s\,p(1-p))$. La lectura da la fracción en los extremos y en el centro. Busca el $s_1$ a partir del cual la mitad de las probabilidades caen fuera de (0,01; 0,99).
>
> Modelo del banco de pruebas (cap. 10): logit P(falla) = β·x, con la temperatura x estandarizada. Antes de ver datos, se sortea β de la previa y se calcula la probabilidad de falla de una celda a x desviaciones típicas sobre la media. Así se ve qué cree la previa sobre algo que sí se entiende: probabilidades.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-5

> **En la práctica.** **Previas por omisión en el software.** Ningún programa serio usa hoy previas planas en silencio. `rstanarm` y `brms` en R traen previas débilmente informativas escaladas con los datos (por ejemplo, una $t$ de Student para el intercepto) y las muestran con `prior_summary`; Bambi, en Python, hace lo mismo sobre PyMC. PyMC no pone previas por omisión: obliga a escribirlas, y `pm.sample_prior_predictive` simula la previa predictiva en una línea. Para elicitar, PreliZ (del proyecto ArviZ) tiene `maxent`, que da la distribución de máxima entropía con la masa pedida en un intervalo, y el paquete SHELF de R implementa el protocolo de Sheffield. En confiabilidad y mantenimiento predictivo, las previas informativas de fábrica (tasas de falla de hojas de datos o de flotas anteriores) son la norma.

## Análisis de sensibilidad: cuánto cambia la conclusión al cambiar la previa

Una previa razonable rara vez es única. El **análisis de sensibilidad** (*sensitivity analysis*) repite la inferencia con varias previas defendibles y mira si la **decisión** cambia, no solo los números.

**Proposición 3.15** (cuánto mueve la previa a la media posterior). Con previa $\text{Beta}(a,b)$, de media $m=a/(a+b)$, e $y$ defectuosas en $n$ celdas, la media posterior cumple

$$
\Bigl|E(p\mid y)-\frac yn\Bigr|=\frac{a+b}{a+b+n}\,\Bigl|m-\frac yn\Bigr|\ \le\ \frac{a+b}{a+b+n}.\tag{3.3}
$$

Para dos previas beta, las medias posteriores difieren en a lo sumo $\frac{a_1+b_1}{a_1+b_1+n}+\frac{a_2+b_2}{a_2+b_2+n}$, que tiende a 0 como $1/n$.

**Demostración · [Proposición 3.15](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-peso).** $E(p\mid y)=\frac{a+y}{a+b+n}=\frac{a+b}{a+b+n}\,m+\frac{n}{a+b+n}\,\frac yn$, un promedio ponderado de la media previa y la proporción. Restando $y/n$ queda $\frac{a+b}{a+b+n}(m-\frac yn)$, y $|m-\frac yn|\le1$ porque los dos están en $[0,1]$. La segunda parte es la desigualdad triangular pasando por $y/n$. $\blacksquare$

∎

El peso de la previa es $(a+b)/(a+b+n)$: con 300 celdas, la previa de la fábrica pesa 0,25 y una previa de 1000 celdas, 0,77. Lo que importa es el **peso relativo**, no si la previa es «informativa» en abstracto.

**Ejemplo 3.16** (cinco previas y la regla de alarma). La fábrica abre una revisión de la línea si $P(p>0{,}03\mid y)>0{,}8$. Cinco previas defendibles: la de la experiencia $\text{Beta}(3,97)$, la elicitada, la uniforme, la de Jeffreys y una «terca» $\text{Beta}(30,970)$, 3 % con el peso de 1000 celdas.

| previa | media, 2 de 50 | media, 12 de 300 | $P(p>0{,}03)$, 12 de 300 | alarma |
|---|---|---|---|---|
| experiencia | 0,0333 | 0,0375 | 0,7775 | no |
| elicitada | 0,0334 | 0,0373 | 0,7782 | no |
| uniforme | 0,0577 | 0,0430 | 0,8769 | sí |
| Jeffreys | 0,0490 | 0,0415 | 0,8456 | sí |
| terca | 0,0305 | 0,0323 | 0,6673 | no |

Con el lote 1 solo, las medias van de 0,0305 a 0,0577: la previa manda. Con los seis lotes, cuatro previas quedan entre 0,0373 y 0,0430, pero la decisión **se parte**: la uniforme y Jeffreys abren la revisión y las otras tres no. Si la fábrica viera diez veces más datos con la misma proporción, 120 de 3000, las cinco darían $P(p>0{,}03)$ entre 0,9960 y 0,9991 y la decisión sería unánime. La conclusión honesta con 300 celdas es «la alarma está en el borde y depende de cuánto se crea en la experiencia previa», y eso hay que decirlo en el informe.

*Diagrama: **Análisis de sensibilidad con cinco previas.** Las posteriores con el lote 1 (izquierda), muy separadas, y con los seis lotes (derecha), donde cuatro se juntan y solo la terca sigue lejos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-diagrama-10))

> **Laboratorio interactivo: Sensibilidad: con pocos y con muchos datos, cambia la previa y mide cuánto se mueve la posterior**
>
> Elige cuántos lotes de la fábrica se observaron (0 a 6) y multiplica esos datos por $m$ (1 a 50) para ver qué pasa con muchos más. Marca las previas que quieras comparar. La gráfica dibuja sus posteriores con la línea de 3 %; la tabla de la lectura da la media, el intervalo de colas y $P(p>0{,}03)$ de cada una, y dice si la regla de alarma da lo mismo con todas. ¿Desde qué $m$ la decisión deja de depender de la previa?
>
> Los lotes son los de la fábrica (2, 1, 3, 1, 2 y 3 defectuosas de 50). «Repetir ×m» multiplica las defectuosas y las celdas, como si se hubieran visto m veces más datos con la misma proporción. La regla de alarma de la fábrica abre una revisión si P(p > 0,03 | y) > 0,8.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#03-lab-2

Cuando la conclusión depende de la previa, hay tres salidas honestas: conseguir más datos, justificar mejor la previa (más expertos, datos históricos) o reportar el rango de conclusiones. Lo que no se vale es elegir la previa después de ver cuál da la respuesta que se quería.

## Ejercicios

**Ejercicio 3.1** ★☆☆. Un proveedor dice que su tasa de defectos es 5 %, «con la experiencia de 200 celdas». Escribe la previa beta y su desviación típica.

**Pista.** Pseudo-observaciones: $a+b=200$ y $a/(a+b)=0{,}05$.

**Solución.** $\text{Beta}(10,190)$, con desviación $\sqrt{0{,}05\cdot0{,}95/201}=0{,}0154$.

**Ejercicio 3.2** ★☆☆. Calcula la previa de Jeffreys para la tasa $\lambda$ de una exponencial y la posterior con $n$ tiempos de suma $t$.

**Pista.** $\log p(y\mid\lambda)=\log\lambda-\lambda y$.

**Solución.** La segunda derivada es $-1/\lambda^2$ por observación: $I(\lambda)=n/\lambda^2$ y $\pi_J\propto1/\lambda$, impropia. La posterior es $\lambda^{n-1}e^{-\lambda t}$, una $\text{Gamma}(n,t)$, propia si $n\ge1$.

**Ejercicio 3.3** ★★☆. Si $\sigma\sim U(0,10)$, ¿cuál es la densidad de $v=\sigma^2$? ¿Es plana?

**Pista.** Usa [(3.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-cambio) con $g(v)=\sqrt v$.

**Solución.** $\pi_v(v)=\frac1{10}\cdot\frac{1}{2\sqrt v}$ en $(0,100)$: no es plana, se dispara cerca de 0. «Uniforme en la desviación» y «uniforme en la varianza» son previas distintas.

**Ejercicio 3.4** ★★☆. Con la previa de Haldane y los seis lotes (12 de 300), da la posterior y compárala con el estimador de máxima verosimilitud.

**Pista.** [Proposición 3.11](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-haldane).

**Solución.** $\text{Beta}(12,288)$, de media $12/300=0{,}04$, exactamente el estimador de máxima verosimilitud. La de Haldane es la previa que «no agrega celdas ficticias».

**Ejercicio 3.5** ★★☆. Demuestra que con $\pi(\lambda)\propto\lambda^{-c}$, $c\ge0$, y $n\ge1$ conteos Poisson de suma $s$, la posterior es propia si y solo si $s>c-1$.

**Pista.** Imita la demostración de [Proposición 3.12](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#bay03-poisson-impropia).

**Solución.** La posterior formal es $\lambda^{s-c}e^{-n\lambda}$. La cola derecha siempre converge; cerca de 0 converge si y solo si $s-c>-1$. Entonces es $\text{Gamma}(s-c+1,\,n)$. Con $c=1$ basta $s\ge1$; con $c=2$ hacen falta $s\ge2$ fallas.

**Ejercicio 3.6** ★★☆. Calcula la previa de Jeffreys de la geométrica: $N$ celdas probadas hasta la primera defectuosa, $P(N=k)=(1-p)^{k-1}p$. Compárala con la de la binomial.

**Pista.** $E(N)=1/p$.

**Solución.** $\log P=\log p+(N-1)\log(1-p)$; menos la segunda derivada es $1/p^2+(N-1)/(1-p)^2$, con esperanza $1/p^2+(1/p-1)/(1-p)^2=1/(p^2(1-p))$. Jeffreys es $\propto p^{-1}(1-p)^{-1/2}$, impropia, distinta de la $\text{Beta}(\frac12,\frac12)$ de la binomial con la misma verosimilitud.

**Ejercicio 3.7** ★★★. Demuestra que para $N(\mu,\sigma^2)$ con los dos parámetros desconocidos, $\sqrt{\det I(\mu,\sigma)}\propto1/\sigma^2$.

**Pista.** Calcula las segundas derivadas de $-\log\sigma-(y-\mu)^2/(2\sigma^2)$ y sus esperanzas.

**Solución.** $\partial^2_\mu=-1/\sigma^2$; $\partial_\mu\partial_\sigma=-2(y-\mu)/\sigma^3$, de esperanza 0; $\partial^2_\sigma=1/\sigma^2-3(y-\mu)^2/\sigma^4$, de esperanza $-2/\sigma^2$. La información de una observación es $\operatorname{diag}(1/\sigma^2,2/\sigma^2)$, con determinante $2/\sigma^4$ y raíz $\sqrt2/\sigma^2$.

**Ejercicio 3.8** ★★★. Con la previa de la fábrica y la terca $\text{Beta}(30,970)$, ¿cuántas celdas con proporción 4 % hacen falta para que sus medias posteriores difieran en menos de 0,002? Usa [(3.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html#eq:bay03-peso).

**Pista.** Con $y/n=0{,}04$, $E(p\mid y)-0{,}04=\frac{a+b}{a+b+n}(m-0{,}04)$ y las dos previas tienen $m=0{,}03$.

**Solución.** La diferencia es $0{,}01\bigl(\frac{1000}{1000+n}-\frac{100}{100+n}\bigr)=\frac{9n}{(1000+n)(100+n)}$. Igualarla a 0,002 da $n^2-3400n+100\,000=0$, con raíces 29,7 y 3370,3: la diferencia es menor que 0,002 con menos de 30 celdas o con más de 3370. Con pocas celdas las dos se quedan cerca de 0,03, y con muchas las dos se acercan a 0,04. Con 300 celdas la diferencia es $0{,}01(0{,}769-0{,}25)=0{,}0052$, como en la tabla (0,0375 contra 0,0323).

## Con la IA

### Prompt para la IA: Elicita mi previa

```
Hazme preguntas, una por una, para elicitar mi previa sobre una proporción que conozco de mi trabajo (por ejemplo, la tasa de devoluciones de un producto): un valor típico, un rango «casi seguro» y la probabilidad de superar un umbral. Después tradúcelas a una beta, dime cuál de mis respuestas no encaja con las otras y muéstrame qué predice esa previa para una muestra de 50.
```

### Prompt para la IA: Revisa mi demostración de la invariancia de Jeffreys

```
Te voy a pasar mi demostración de que la previa de Jeffreys es invariante ante una reparametrización. Revisa la regla de la cadena en el score, el paso de la varianza del score a la información y el valor absoluto de la derivada. Señala el primer error sin darme la demostración completa.
```

## La idea clave

Una previa informativa se elicita pidiendo más afirmaciones que parámetros: «típico 3 %, casi seguro entre 1 % y 6 %» se vuelve la Beta(3,684; 116,65), y el valor típico sirve para comprobar. La uniforme no representa ignorancia, porque deja de ser plana al cambiar de escala; la previa de Jeffreys, $\sqrt{I(\theta)}$, sí es la misma en cualquier escala, aunque depende del diseño del experimento y a menudo es impropia. Una impropia solo sirve si la posterior es propia: con cero defectuosas, la Beta(0, 0) no da posterior. Las previas débilmente informativas fijan la escala y se revisan con su predictiva, y el análisis de sensibilidad dice si la decisión depende de la elección: con 12 de 300, la alarma de la fábrica se parte. **La previa es parte del modelo: se declara, se justifica y se somete a un análisis de sensibilidad.**

## Pruébate

### Pruébate

- **¿Por qué se piden más afirmaciones que parámetros al elicitar?**
  Respuesta: Porque las que sobran sirven para comprobar que la opinión es coherente; con la previa elicitada, el típico 3 % cae en el cuantil 0,55.
- **¿Qué densidad tiene el logit de $p$ si $p$ es uniforme?**
  Respuesta: La logística, $e^\varphi/(1+e^\varphi)^2$, que no es plana.
- **¿Qué previa de Jeffreys tiene la binomial?**
  Respuesta: La Beta(½, ½), proporcional a $p^{-1/2}(1-p)^{-1/2}$.
- **¿Cuándo es propia la posterior con la previa de Haldane?**
  Respuesta: Cuando hay al menos un éxito y al menos un fracaso: $0<y<n$.
- **¿Por qué una previa impropia no sirve para el factor de Bayes?**
  Respuesta: Porque la verosimilitud marginal queda definida solo hasta una constante arbitraria.
- **¿Qué mide el peso $(a+b)/(a+b+n)$?**
  Respuesta: La fracción de la media posterior que aporta la previa; con la de la fábrica y 300 celdas, 0,25.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la paradoja de Bertrand y qué dice sobre el principio de razón insuficiente?
   Pista: busca «Bertrand paradox chord».
2. ¿Cómo eligen las previas de máxima entropía de Jaynes la distribución con ciertas restricciones?
   Pista: busca «maximum entropy prior Jaynes».
3. ¿Qué son las clases de previas con ε-contaminación y para qué sirven en la robustez bayesiana?
   Pista: busca «epsilon contamination class robust Bayesian».
4. ¿Qué son las previas de complejidad penalizada (PC priors) de Simpson y coautores?
   Pista: busca «penalised complexity priors Simpson 2017».
5. ¿Qué son las previas de coincidencia de probabilidad (probability matching priors)?
   Pista: busca «probability matching prior Welch Peers».

## Para saber más

### Para saber más

- [Jeffreys prior](https://en.wikipedia.org/wiki/Jeffreys_prior) · definición, invariancia y ejemplos, en inglés
- [Prior probability](https://en.wikipedia.org/wiki/Prior_probability) · previas informativas, no informativas e impropias, en inglés
- [Prior Choice Recommendations (Stan)](https://github.com/stan-dev/stan/wiki/Prior-Choice-Recommendations) · las recomendaciones del equipo de Stan para elegir previas, en inglés
- [A weakly informative default prior distribution for logistic and other regression models](https://arxiv.org/abs/0901.4011) · el artículo de Gelman, Jakulin, Pittau y Su (2008), en inglés
- [The formal definition of reference priors](https://arxiv.org/abs/0904.0156) · Berger, Bernardo y Sun (2009), en inglés
- [PreliZ](https://preliz.readthedocs.io/) · biblioteca de Python para elicitar previas, en inglés
- [SHELF](https://shelf.sites.sheffield.ac.uk/) · el protocolo de elicitación de Sheffield, en inglés

---

# Estimación paramétrica bayesiana y teoría de la decisión

*La fábrica tiene la posterior Beta(15, 385) para su tasa de celdas defectuosas y tiene que reportar un número para la reserva de garantías. ¿La media, 0,0375? ¿La moda, 0,0352? Si quedarse corto con la reserva cuesta cuatro veces más que pasarse, la respuesta correcta es el cuantil 0,8: 0,0452. Este capítulo convierte la estimación en una decisión: define la pérdida, el riesgo frecuentista y el riesgo de Bayes, demuestra qué estimador minimiza cada pérdida, muestra que el MAP es máxima verosimilitud penalizada, prueba que los estimadores de Bayes son admisibles, cuenta la paradoja de Stein con las veinte plantas y termina con la consistencia: con suficientes datos, la posterior encuentra la verdad, si la previa no la excluyó.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html.

El material de Matemática está en proceso de curado: puede tener errores.

La posterior del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) es toda la información sobre $\theta$, pero las decisiones piden un número: cuántas celdas de repuesto comprar, qué tasa poner en el contrato, cuánto reservar para garantías. Este capítulo responde cuál número, y la respuesta depende de cuánto cuesta equivocarse de cada lado. Es la teoría de la decisión de Abraham Wald (1950), en su versión bayesiana.

## Funciones de pérdida, riesgo frecuentista y riesgo de Bayes

> **Imagínalo así.** Una panadería decide cuántos panes hornear mañana. Si hornea de más, pierde el costo de la harina de los que sobran; si hornea de menos, pierde la venta y el cliente se va a otra panadería, que cuesta más. Aunque su mejor pronóstico de la demanda sea 100, conviene hornear algo más de 100. El pronóstico no cambió: cambió la decisión, porque los dos errores no cuestan lo mismo.

**Observación 4.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio de Inferencia estadística, tiene la posterior $\text{Beta}(15,385)$ para su proporción de celdas defectuosas $p$, después de 12 defectuosas en 300 con la previa $\text{Beta}(3,97)$ ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Con esa tasa calcula la reserva para garantías: si la subestima, paga reemplazos no presupuestados y multas, y si la sobrestima, inmoviliza dinero. Su área de finanzas estima que **subestimar cuesta 4 veces más que sobrestimar**. También usa las 20 baterías de autonomía y las veinte plantas de la red. Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 4.2** (pérdida, riesgo y riesgo de Bayes). Una **función de pérdida** (*loss function*) $\mathcal L(\theta,a)\ge0$ dice cuánto cuesta tomar la acción $a$ si el valor verdadero es $\theta$. Un **estimador** o regla de decisión $\delta$ asigna una acción $\delta(y)$ a cada muestra posible. Su **riesgo frecuentista** (*frequentist risk*) es la pérdida promedio sobre las muestras, con $\theta$ fijo:

$$
R(\theta,\delta)=E_\theta\bigl[\mathcal L(\theta,\delta(Y))\bigr]=\int\mathcal L(\theta,\delta(y))\,p(y\mid\theta)\,dy .
$$

Dada una previa $\pi$, el **riesgo de Bayes** (*Bayes risk*) es $r(\pi,\delta)=\int R(\theta,\delta)\,\pi(\theta)\,d\theta$, y la **pérdida esperada posterior** (*posterior expected loss*) de la acción $a$ es $\rho(a\mid y)=\int\mathcal L(\theta,a)\,\pi(\theta\mid y)\,d\theta$. Un **estimador de Bayes** $\delta^\pi$ es uno que minimiza $r(\pi,\delta)$.

Con la **pérdida cuadrática** $\mathcal L(\theta,a)=(a-\theta)^2$, el riesgo es el **error cuadrático medio** (*mean squared error*, ECM) de Inferencia estadística, que se descompone en varianza más sesgo al cuadrado.

**Ejemplo 4.3** (la proporción contra la media posterior con 20 celdas). Con $n=20$ celdas e $y$ defectuosas, compara la proporción $\delta_1=y/20$ con la media posterior de la previa $\text{Beta}(2,2)$, $\delta_2=(y+2)/24$. La primera es insesgada: $R(p,\delta_1)=p(1-p)/20$. La segunda tiene varianza $20p(1-p)/24^2$ y sesgo $(20p+2)/24-p=(2-4p)/24$, así que

$$
R(p,\delta_2)=\frac{20p(1-p)+(2-4p)^2}{576}.
$$

En $p=0{,}05$ los riesgos son 0,00237 y 0,00727: la proporción gana por mucho. En $p=0{,}5$ son 0,0125 y 0,00868: gana la media posterior. Las curvas se cruzan en $p=0{,}20$ y $p=0{,}80$. **Ningún estimador gana para todo $p$**, y el riesgo frecuentista no basta para elegir. El riesgo de Bayes sí da un número por estimador: con la previa uniforme, $r=0{,}008333$ para la proporción y $0{,}008102$ para $\delta_2$; con la $\text{Beta}(2,2)$, $0{,}0100$ y $0{,}008333$.

*Diagrama: **Riesgo cuadrático con n = 20.** La proporción $y/20$ (azul), cero en los extremos y 0,0125 en el centro, y la media posterior $(y+2)/24$ (verde), casi plana; se cruzan en 0,20 y 0,80. Con línea discontinua, el estimador minimax de riesgo constante 0,00835. Los puntos son las mil repeticiones simuladas de la práctica.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-4))

La pregunta bayesiana se hace **después** de ver los datos: con la posterior en la mano, ¿qué acción minimiza la pérdida que espero? El siguiente teorema dice que esa pregunta, hecha dato por dato, resuelve también la de antes de ver los datos.

**Teorema 4.4** (el estimador de Bayes se calcula dato por dato). Si para cada $y$ la acción $\delta^\pi(y)$ minimiza la pérdida esperada posterior $\rho(a\mid y)$, y $r(\pi,\delta^\pi)<\infty$, entonces $\delta^\pi$ minimiza el riesgo de Bayes: $r(\pi,\delta^\pi)\le r(\pi,\delta)$ para todo estimador $\delta$.

**Demostración · [Teorema 4.4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-fubini).** La idea es intercambiar el orden de las dos integrales. Como la pérdida es no negativa, el teorema de Tonelli permite escribir, con $p(y\mid\theta)\pi(\theta)=\pi(\theta\mid y)\,m(y)$,

$$
r(\pi,\delta)=\int\!\!\int\mathcal L(\theta,\delta(y))\,p(y\mid\theta)\,\pi(\theta)\,dy\,d\theta=\int\Bigl[\int\mathcal L(\theta,\delta(y))\,\pi(\theta\mid y)\,d\theta\Bigr]m(y)\,dy=\int\rho(\delta(y)\mid y)\,m(y)\,dy .
$$

Para cada $y$, $\rho(\delta^\pi(y)\mid y)\le\rho(\delta(y)\mid y)$; integrando contra $m(y)\ge0$, $r(\pi,\delta^\pi)\le r(\pi,\delta)$. $\blacksquare$

∎

*Diagrama: **Dos maneras de llegar al riesgo de Bayes.** Una tabla de $\theta$ por $y$ con la pérdida pesada por la probabilidad conjunta. Promediando cada fila sobre $y$ sale $R(\theta,\delta)$, y luego con la previa, $r(\pi,\delta)$; promediando cada columna con la posterior sale $\rho(y)$, y luego con la marginal $m(y)$, el mismo $r(\pi,\delta)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-5))

*Diagrama: **Flujo de la decisión bayesiana.** Previa y datos dan la posterior; con la pérdida se calcula la pérdida esperada posterior y se minimiza: sale el estimador de Bayes, que es la media, la mediana, un cuantil o la moda según la pérdida. Antes de ver los datos, el riesgo frecuentista promedia sobre $y$ con $\theta$ fijo y el riesgo de Bayes promedia además sobre $\theta$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-1))

### Práctica (en la terminal): El error cuadrático medio de dos estimadores, por simulación

Vas a simular mil experimentos de 20 celdas para varios valores de la tasa verdadera y comparar el error cuadrático medio de la proporción y de la media posterior con previa $\text{Beta}(2,2)$, con las fórmulas exactas al lado. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `ecm_binomial.py` en la carpeta.

```
"""Error cuadrático medio de la proporción y de la media posterior con previa Beta(2, 2).

Uso: python ecm_binomial.py   (en la carpeta estadistica-bayesiana)
"""
import numpy as np
import matplotlib.pyplot as plt

rng = np.random.default_rng(2026)
n, reps = 20, 1000
ps = [0.05, 0.1, 0.2, 0.3, 0.5]

print("   p   ECM prop (sim)  ECM Beta(2,2) (sim)  | exacto prop  exacto Beta(2,2)")
sim1, sim2 = [], []
for p in ps:
    y = rng.binomial(n, p, reps)          # mil experimentos de 20 celdas
    prop = y / n                          # proporción muestral (el EMV)
    post = (y + 2) / (n + 4)              # media posterior con Beta(2, 2): (y + a)/(n + a + b)
    e1, e2 = np.mean((prop - p) ** 2), np.mean((post - p) ** 2)
    sim1.append(e1); sim2.append(e2)
    r1 = p * (1 - p) / n
    r2 = (n * p * (1 - p) + (2 - 4 * p) ** 2) / (n + 4) ** 2   # varianza + sesgo²
    print(f"{p:5.2f}   {e1:.5f}         {e2:.5f}              | {r1:.5f}      {r2:.5f}")

# Dónde se cruzan los riesgos exactos
g = np.linspace(0.001, 0.999, 9999)
r1 = g * (1 - g) / n
r2 = (n * g * (1 - g) + (2 - 4 * g) ** 2) / (n + 4) ** 2
cruce = g[np.where(np.diff(np.sign(r1 - r2)))[0]]
print("Los riesgos exactos se cruzan en p =", np.round(cruce, 3))

plt.plot(g, r1, label="proporción y/20")
plt.plot(g, r2, label="media posterior (y+2)/24")
plt.plot(ps, sim1, "o", color="C0")
plt.plot(ps, sim2, "o", color="C1")
plt.xlabel("p verdadera")
plt.ylabel("error cuadrático medio")
plt.legend()
plt.title("Cada estimador gana en una parte del rango")
plt.savefig("ecm_binomial.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python ecm_binomial.py
```

**Qué observar:** la tabla simulada da, para $p=0{,}05;\ 0{,}1;\ 0{,}2;\ 0{,}3;\ 0{,}5$, ECM de la proporción 0,00248; 0,00460; 0,00805; 0,01001; 0,01166 y de la media posterior 0,00779; 0,00750; 0,00800; 0,00810; 0,00810. La proporción gana cerca de los extremos y la media posterior en el centro, con el cruce exacto en $p=0{,}202$ y $0{,}798$. En $p=0{,}2$, justo en el cruce, la simulación da ganadora por poco a la media posterior y la fórmula a la proporción: con mil repeticiones, una diferencia de 0,00006 está dentro del error de Monte Carlo. El programa tarda menos de un segundo.

## Teorema: la media posterior minimiza la pérdida cuadrática; la mediana, la absoluta; la moda, la 0-1 (demostración)

Por [Teorema 4.4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-fubini), basta minimizar $\rho(a\mid y)$ para cada $y$. Sea $F$ la función de distribución posterior de $\theta$ y supón $E(|\theta|\mid y)<\infty$.

**Definición 4.5** (pérdida lineal asimétrica). Con costos $k_u,k_o>0$, la **pérdida lineal asimétrica** (*asymmetric linear loss*, o *pinball loss* en pronóstico) cobra $k_u$ por unidad de **subestimación** y $k_o$ por unidad de **sobrestimación**:

$$
\mathcal L(\theta,a)=\begin{cases}k_u(\theta-a)&\text{si }a<\theta,\\ k_o(a-\theta)&\text{si }a\ge\theta.\end{cases}
$$

Con $k_u=k_o=1$ es la **pérdida absoluta** $|a-\theta|$.

**Teorema 4.6** (el estimador óptimo según la pérdida). 1. Con pérdida cuadrática, el estimador de Bayes es la **media posterior** $E(\theta\mid y)$.
2. Con pérdida lineal asimétrica, es cualquier **cuantil** $k_u/(k_u+k_o)$ de la posterior; con la absoluta, la **mediana**.
3. Con la pérdida 0-1 $\mathcal L_\varepsilon(\theta,a)=\mathbf 1\{|\theta-a|>\varepsilon\}$, si la densidad posterior es continua y estrictamente unimodal con moda $\theta^\ast$, el estimador de Bayes $a_\varepsilon$ cumple $|a_\varepsilon-\theta^\ast|\le\varepsilon$, y tiende a la **moda** cuando $\varepsilon\to0$.

**Demostración · [Teorema 4.6](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-estimadores).** **1.** Sumando y restando $\mu=E(\theta\mid y)$, $\rho(a)=E[(\theta-\mu+\mu-a)^2\mid y]=\operatorname{Var}(\theta\mid y)+(\mu-a)^2$, porque el término cruzado $2(\mu-a)E(\theta-\mu\mid y)$ vale cero. Se minimiza en $a=\mu$, y el mínimo es la varianza posterior.

**2.** Por Fubini, $E[(a-\theta)_+]=E\int_{-\infty}^a\mathbf 1\{\theta\le t\}\,dt=\int_{-\infty}^aF(t)\,dt$ y, del mismo modo, $E[(\theta-a)_+]=\int_a^\infty(1-F(t))\,dt$. Entonces

$$
\rho(a)=k_o\int_{-\infty}^aF(t)\,dt+k_u\int_a^\infty\bigl(1-F(t)\bigr)\,dt ,
$$

cuyas derivadas laterales son $k_oF(a^\pm)-k_u(1-F(a^\pm))=(k_o+k_u)F(a^\pm)-k_u$. Como $F$ es creciente, $\rho$ es convexa: decrece mientras $F(a)<k_u/(k_u+k_o)$ y crece cuando $F(a)>k_u/(k_u+k_o)$. Su mínimo está en los $a$ con $F(a^-)\le q\le F(a)$, $q=k_u/(k_u+k_o)$: los cuantiles $q$. Con $k_u=k_o$, $q=\frac12$.

**3.** $\rho(a)=1-\Pi(a-\varepsilon\le\theta\le a+\varepsilon\mid y)$: hay que encontrar la ventana de ancho $2\varepsilon$ con más probabilidad. La masa de la ventana, $M(a)=F(a+\varepsilon)-F(a-\varepsilon)$, tiene derivada $\pi(a+\varepsilon\mid y)-\pi(a-\varepsilon\mid y)$, así que en el máximo las densidades de los dos extremos son iguales. Si los dos extremos estuvieran del mismo lado de la moda, la densidad sería estrictamente monótona entre ellos y no podrían ser iguales. Entonces $\theta^\ast\in[a_\varepsilon-\varepsilon,a_\varepsilon+\varepsilon]$, es decir, $|a_\varepsilon-\theta^\ast|\le\varepsilon$. $\blacksquare$

∎

**Ejemplo 4.7** (la tasa para la reserva de garantías). Con la posterior $\text{Beta}(15,385)$ y $k_u=4$, $k_o=1$, el estimador de Bayes es el cuantil $4/5=0{,}8$:

$$
\delta^\pi(y)=F^{-1}(0{,}8)=0{,}0452 .
$$

Las otras respuestas: media 0,0375, mediana 0,0367 y moda $(15-1)/(400-2)=0{,}0352$. La posterior es algo asimétrica a la derecha, por eso moda < mediana < media. Con la pérdida asimétrica de finanzas, la pérdida esperada es 0,0141 (en unidades de tasa por costo de sobrestimar) con el cuantil, 0,0188 con la media, 0,0199 con la mediana y 0,0225 con la moda: reportar la media le costaría a la fábrica un tercio más, en promedio. Reportar 0,0452 no es «inflar» la tasa: es decir que, con lo que se sabe, la tasa verdadera queda por debajo de ese valor con probabilidad 0,8, el punto donde un error de cada lado cuesta lo mismo en promedio.

*Diagrama: **Cuatro funciones de pérdida** contra el error $a-\theta$: la cuadrática (parábola), la absoluta (una V), la lineal asimétrica 4 : 1 (una V torcida que castiga más subestimar) y la 0-1 con ventana $2\varepsilon$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-2))

*Diagrama: **La posterior de la fábrica y sus cuatro estimadores.** La Beta(15, 385) con la moda 0,0352, la mediana 0,0367, la media 0,0375 y el cuantil 0,8, 0,0452, que deja el área sombreada de 0,8 a su izquierda.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-3))

> **Laboratorio interactivo: Elige una pérdida (cuadrática, absoluta, asimétrica) y mira dónde cae el estimador óptimo sobre una posterior sesgada**
>
> Elige la posterior (la de la fábrica, la del lote 1 o una muy sesgada) y la pérdida; con la asimétrica, mueve cuánto más cuesta subestimar, y con la 0-1, el ancho de la ventana. La gráfica de arriba dibuja la posterior con el óptimo, la media, la mediana y la moda; la de abajo, la pérdida esperada $\rho(a)$ calculada en una malla fina, con su mínimo. La lectura compara el óptimo con el cuantil $k/(k+1)$ y da la pérdida esperada de los otros estimadores.
>
> El laboratorio calcula ρ(a) = E[L(θ, a) | y] integrando en una malla fina y busca su mínimo. Con la asimétrica, compara el óptimo con el cuantil k/(k+1); con la 0-1, achica ε y mira el óptimo acercarse a la moda.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-1

> **Laboratorio interactivo: Juego de predicción: sobre una posterior bimodal, adivina dónde caen la media, la mediana y la moda antes de mostrarlas**
>
> El lote viene de uno de dos proveedores, uno con tasa baja y otro con tasa alta, y la posterior de su tasa es una mezcla de dos betas con semilla. Mueve tus tres apuestas y pulsa «Comprobar»: aparecen los valores verdaderos, tus errores y cuánto vale la densidad en la media comparada con el pico. «Otra posterior» sortea otra mezcla.
>
> El lote viene de uno de dos proveedores de celdas, uno con tasa baja y otro con tasa alta, y no se sabe de cuál: la posterior de su tasa tiene dos jorobas. Mueve tus tres apuestas (triángulos) y pulsa «Comprobar».
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-3

## El estimador MAP y su relación con la máxima verosimilitud penalizada

La pérdida 0-1 lleva a la moda, que tiene nombre propio y una lectura que conecta con la estadística clásica.

**Definición 4.8** (estimador de máximo a posteriori). El **estimador MAP** (*maximum a posteriori*, máximo a posteriori) es la moda de la posterior:

$$
\hat\theta_{\text{MAP}}=\arg\max_\theta\ \pi(\theta\mid y)=\arg\max_\theta\ \bigl[\log p(y\mid\theta)+\log\pi(\theta)\bigr].\tag{4.1}
$$

La constante $m(y)$ no depende de $\theta$ y desaparece. La forma de la derecha dice lo esencial: el MAP es el **estimador de máxima verosimilitud penalizada** (*penalized maximum likelihood*) con penalización $-\log\pi(\theta)$. Con una previa plana es el estimador de máxima verosimilitud. Por [Teorema 4.6](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-estimadores) es el límite de los estimadores de Bayes con pérdida 0-1, aunque en general no es el estimador de Bayes de ninguna pérdida fija.

**Proposición 4.9** (el MAP de una media normal es mínimos cuadrados penalizados). Si $y_1,\dots,y_n\sim N(\mu,\sigma^2)$ con $\sigma$ conocida y $\mu\sim N(\mu_0,\tau^2)$, entonces

$$
\hat\mu_{\text{MAP}}=\arg\min_\mu\Bigl[\sum_{i=1}^n(y_i-\mu)^2+\lambda(\mu-\mu_0)^2\Bigr]=\frac{n\bar y+\lambda\mu_0}{n+\lambda},\qquad\lambda=\frac{\sigma^2}{\tau^2}.\tag{4.2}
$$

**Demostración · [Proposición 4.9](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-map-normal).** Salvo constantes, $\log p(y\mid\mu)+\log\pi(\mu)=-\frac{1}{2\sigma^2}\sum(y_i-\mu)^2-\frac{1}{2\tau^2}(\mu-\mu_0)^2$. Multiplicar por $-2\sigma^2<0$ cambia el máximo por un mínimo y deja $\sum(y_i-\mu)^2+\frac{\sigma^2}{\tau^2}(\mu-\mu_0)^2$. La derivada, $-2\sum(y_i-\mu)+2\lambda(\mu-\mu_0)=-2n(\bar y-\mu)+2\lambda(\mu-\mu_0)$, se anula en $\mu=(n\bar y+\lambda\mu_0)/(n+\lambda)$, y la segunda derivada, $2(n+\lambda)$, es positiva. $\blacksquare$

∎

**Ejemplo 4.10** (la autonomía media, penalizada hacia 12 horas). Las 20 baterías tienen $\bar y=11{,}645$ h. Con $\sigma=0{,}9$ y la previa $N(12;\,0{,}3^2)$ del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html), $\lambda=0{,}81/0{,}09=9$ y

$$
\hat\mu_{\text{MAP}}=\frac{20\cdot11{,}645+9\cdot12}{29}=11{,}7552,
$$

la media posterior del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) (en la normal, media, mediana y moda coinciden). La previa vale como 9 baterías extra que midieron exactamente 12 h. Con $\tau=1$, $\lambda=0{,}81$ y el MAP es 11,6588; con $\tau=0{,}1$, $\lambda=81$ y el MAP es 11,9297.

Con una previa $\text{Beta}(a,b)$, el MAP de una proporción es $(y+a-1)/(n+a+b-2)$: con la de la fábrica, $14/398=0{,}0352$, frente a la máxima verosimilitud $12/300=0{,}04$. En regresión, la misma idea da *ridge* (previa normal sobre los coeficientes, penalización cuadrática) y *lasso* (previa de Laplace, penalización con valor absoluto), que se desarrollan en el [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html); su versión clásica está en [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) y en [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html).

**Observación 4.11** (el MAP depende de la escala). La moda de una densidad no sobrevive a un cambio de variable, porque el factor $|g'(\varphi)|$ de la regla del cambio de variable del [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html) mueve el pico. Para $\text{Beta}(a,b)$ y $\varphi=\operatorname{logit}p$, la densidad de $\varphi$ es proporcional a $p^a(1-p)^b$, con pico en $p=a/(a+b)$. Con $\text{Beta}(15,385)$, la moda en la escala de $p$ es 0,0352, y la moda en la escala logit, devuelta a $p$, es $15/400=0{,}0375$. La mediana y los demás cuantiles sí se transforman bien con funciones crecientes. En alta dimensión, además, la moda puede ser un punto atípico: casi toda la probabilidad de una normal en 100 dimensiones está lejos de su pico.

*Diagrama: **El MAP de la autonomía como mínimos cuadrados penalizados.** El MAP contra el peso $\lambda=\sigma^2/\tau^2$ en escala logarítmica: sube de 11,645 h (la media de los datos) a 12 h (la media previa), y pasa por 11,7552 en $\lambda=9$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-6))

*Diagrama: **El MAP depende de la escala.** La Beta(15, 385) en la escala de $p$, con moda 0,0352, y en la escala logit, con moda en $-3{,}245$, que devuelta a $p$ da 0,0375.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-7))

> **Laboratorio interactivo: MAP como mínimos cuadrados penalizados: mueve la varianza de la previa normal y mira el MAP seguir al estimador penalizado con el λ que le corresponde**
>
> Mueve la desviación $\tau$ de la previa (en escala logarítmica) y la desviación $\sigma$ de una batería. Arriba, las dos partes del criterio, $\sum(y_i-\mu)^2$ y $\lambda(\mu-12)^2$, su suma y, punteada encima, $-2\sigma^2\log\pi(\mu\mid y)$ más una constante, que coincide con la suma. Abajo, el camino del MAP cuando $\lambda$ va de 0,01 a 1000. La lectura da $\lambda$, la cuenta de [(4.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#eq:bay04-map-normal) y el peso de la previa. El botón carga la previa del cap. 2.
>
> Datos: las 20 baterías de autonomía (media 11,645 h). Previa N(12, τ²) para la media μ, con σ conocida. El MAP minimiza Σ(yᵢ − μ)² + λ(μ − 12)² con λ = σ²/τ²: una previa normal es una penalización cuadrática hacia 12.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-4

## Admisibilidad de los estimadores de Bayes

Que ningún estimador gane para todo $\theta$ no impide descartar algunos: los que pierden en todas partes.

**Definición 4.12** (admisibilidad). Un estimador $\delta'$ **domina** a $\delta$ si $R(\theta,\delta')\le R(\theta,\delta)$ para todo $\theta$, con desigualdad estricta para algún $\theta$. Un estimador es **inadmisible** si algún otro lo domina, y **admisible** (*admissible*) si ninguno lo domina.

**Teorema 4.13** (los estimadores de Bayes son admisibles). Si $\delta^\pi$ es el único estimador de Bayes para la previa $\pi$ (cualquier otro estimador de Bayes coincide con él con probabilidad 1 bajo cada $\theta$) y $r(\pi,\delta^\pi)<\infty$, entonces $\delta^\pi$ es admisible.

**Demostración · [Teorema 4.13](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-bayes-admisible).** Supón que $\delta'$ domina a $\delta^\pi$. Integrando $R(\theta,\delta')\le R(\theta,\delta^\pi)$ contra $\pi$, $r(\pi,\delta')\le r(\pi,\delta^\pi)<\infty$. Como $\delta^\pi$ minimiza el riesgo de Bayes, también $r(\pi,\delta^\pi)\le r(\pi,\delta')$, así que son iguales y $\delta'$ es otro estimador de Bayes. Por la unicidad, $\delta'=\delta^\pi$ con probabilidad 1 bajo cada $\theta$, y entonces $R(\theta,\delta')=R(\theta,\delta^\pi)$ para todo $\theta$, en contra de la desigualdad estricta de la dominación. $\blacksquare$

∎

Con pérdida cuadrática y una previa propia con varianza finita, la media posterior es el único estimador de Bayes, así que **toda media posterior de una previa propia es admisible**: la $(y+2)/24$ del ejemplo lo es. Admisible no quiere decir bueno: el estimador constante $\delta\equiv0{,}03$, que ignora los datos, es el estimador de Bayes de una previa que pone toda la masa en 0,03, tiene riesgo 0 en $p=0{,}03$ y nadie le gana allí: es admisible, y pésimo casi siempre. En cambio, la proporción de solo las primeras 10 de las 20 celdas tiene riesgo $p(1-p)/10$, el doble que la de las 20 en todo $p$: está dominada. El **teorema de la clase completa** de Wald dice, bajo condiciones de regularidad, que todo estimador admisible es de Bayes o límite de estimadores de Bayes; la proporción $y/n$, por ejemplo, es admisible y es el límite de las medias posteriores con $\text{Beta}(\varepsilon,\varepsilon)$.

**Corolario 4.14** (un estimador de Bayes de riesgo constante es minimax). Si $\delta^\pi$ es de Bayes para $\pi$ y su riesgo $R(\theta,\delta^\pi)=c$ es constante, entonces minimiza el riesgo máximo: $\sup_\theta R(\theta,\delta)\ge c$ para todo $\delta$.

**Demostración · [Corolario 4.14](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-minimax).** Si hubiera $\delta$ con $\sup_\theta R(\theta,\delta)<c$, entonces $r(\pi,\delta)<c=r(\pi,\delta^\pi)$, y $\delta^\pi$ no sería de Bayes. $\blacksquare$

∎

Para la binomial, la previa $\text{Beta}(\sqrt n/2,\sqrt n/2)$ da el estimador $(y+\sqrt n/2)/(n+\sqrt n)$, de riesgo constante $n/(4(n+\sqrt n)^2)$: con $n=20$, la previa es $\text{Beta}(2{,}236;\,2{,}236)$ y el riesgo, 0,00835. La $\text{Beta}(2,2)$ de la práctica está muy cerca de ella.

*Diagrama: **Admisibilidad con tres estimadores, n = 20.** La proporción de las 20 celdas (azul); la de solo 10 (naranja discontinuo), con el doble de riesgo en todo $p$: dominada. Y la constante 0,03 (morada), con riesgo cero en $p=0{,}03$: admisible, aunque sea mala casi siempre.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-8))

## El efecto de Stein y la contracción hacia una media común

Si cada planta estima su tasa con sus propias celdas, ¿puede ayudar mirar las otras plantas? Charles Stein (1956) dio una respuesta que pareció un error.

**Teorema 4.15** (James-Stein). Sea $X\sim N_k(\theta,I)$, con $k\ge3$ y pérdida $\|\delta-\theta\|^2$. El estimador de James y Stein (1961)

$$
\delta^{JS}(X)=\Bigl(1-\frac{k-2}{\|X\|^2}\Bigr)X\tag{4.3}
$$

tiene riesgo $R(\theta,\delta^{JS})=k-(k-2)^2\,E_\theta\bigl[1/\|X\|^2\bigr]<k=R(\theta,X)$ para todo $\theta$: domina al estimador de máxima verosimilitud $X$, que es inadmisible.

**Demostración · [Teorema 4.15](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-james-stein).** Se usa el **lema de Stein**: si $Z\sim N(\theta,1)$ y $h$ es derivable con $E|h'(Z)|<\infty$, entonces $E[(Z-\theta)h(Z)]=E[h'(Z)]$, que sale integrando por partes con $\phi'(z-\theta)=-(z-\theta)\phi(z-\theta)$. Escribe $\delta^{JS}=X-g(X)$ con $g(x)=(k-2)x/\|x\|^2$. Entonces

$$
E\|\delta^{JS}-\theta\|^2=E\|X-\theta\|^2-2\sum_iE[(X_i-\theta_i)g_i(X)]+E\|g(X)\|^2 .
$$

El primer término es $k$. Por el lema, coordenada a coordenada, $E[(X_i-\theta_i)g_i(X)]=E[\partial_ig_i(X)]$, y $\sum_i\partial_i\frac{x_i}{\|x\|^2}=\sum_i\bigl(\frac{1}{\|x\|^2}-\frac{2x_i^2}{\|x\|^4}\bigr)=\frac{k-2}{\|x\|^2}$, así que el término del medio es $-2(k-2)^2E[1/\|X\|^2]$. El último es $(k-2)^2E[1/\|X\|^2]$. Sumando queda $k-(k-2)^2E[1/\|X\|^2]$. La esperanza es finita porque $k\ge3$: cerca del origen, $1/\|x\|^2$ es integrable en dimensión 3 o más. $\blacksquare$

∎

La lectura bayesiana quita el misterio. Si $\theta_i\sim N(\mu,\tau^2)$, la media posterior de cada $\theta_i$ es $\mu+(1-B)(X_i-\mu)$ con $B=1/(1+\tau^2)$: se **contrae** hacia la media común, más cuanto más se parecen los $\theta_i$. James-Stein estima $B$ con los propios datos; hacia la media común $\bar X$, con $k\ge4$, la versión es $\bar X+\bigl(1-\frac{k-3}{S}\bigr)_+(X-\bar X)$, con $S=\sum(X_i-\bar X)^2$ y la parte positiva $(\cdot)_+$ para no pasarse del centro. Es **Bayes empírico**: la previa se estima con los datos, como en el [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html).

**Ejemplo 4.16** (las veinte plantas, contraídas). Supón que cada una de las veinte plantas prueba 100 celdas, con sus tasas verdaderas de `celdas.py` (que solo se conocen en la simulación). Con NumPy y semilla 2026, en la primera muestra la media de las proporciones es 0,0475, la varianza de cada una se estima con $\bar X(1-\bar X)/100$ y el factor de contracción sale 0,299: cada proporción se acerca un 70 % a la media. El error cuadrático total baja de 0,00576 a 0,00475. En mil repeticiones, de 0,00836 a 0,00486: **42 % menos**. Pero el total no es cada uno: la planta 13, la problemática, con tasa verdadera 0,0940 y proporción 0,10 en esa muestra, queda contraída a 0,0632, mucho peor que su proporción. La contracción ayuda al conjunto y perjudica a la planta que es distinta de verdad; el modelo jerárquico del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html) deja que los datos decidan cuánto contraer.

*Diagrama: **Contracción de James-Stein con las veinte plantas.** Por cada planta, la proporción cruda de 100 celdas (azul), la flecha hasta la estimación contraída (verde) hacia la media común 0,0475 y la tasa verdadera (raya negra). El error total baja 42 % en promedio, pero la planta 13 queda lejos de su tasa real.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-9))

> **Laboratorio interactivo: Contracción de James-Stein: varias medias a la vez, y el error total de estimarlas por separado frente a contraerlas**
>
> Elige el problema (k medias normales o las veinte plantas con 100 celdas cada una) y hacia dónde contraer (la media común o el cero). Mueve $k$, la dispersión $\tau$ de las medias verdaderas y su centro. Arriba, una repetición con los valores verdaderos, las estimaciones por separado y las contraídas; abajo, el error total promedio de cada una mientras se acumulan repeticiones con «Repetir 2000 veces». Contrae hacia el cero con el centro en 6: ¿cuánto se gana?
>
> James-Stein hacia la media común: X̄ + (1 − (k − 3)σ²/S)₊ (X − X̄), con S = Σ(Xᵢ − X̄)². Hacia el cero: (1 − (k − 2)σ²/‖X‖²)₊ X. Con las plantas, σ² se estima con la proporción promedio. Las medias verdaderas se sortean una vez por semilla; las repeticiones cambian solo el ruido.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-2

## Propiedades asintóticas: consistencia de la posterior

Todo lo anterior supone un $n$ dado. Queda la pregunta de fondo: con datos sin fin, ¿la posterior encuentra el valor verdadero?

**Definición 4.17** (consistencia de la posterior). Con $y_1,y_2,\dots$ independientes de $p(\cdot\mid\theta_0)$, la posterior es **consistente** en $\theta_0$ (*posterior consistency*) si para todo entorno $U$ de $\theta_0$, $\Pi(\theta\in U\mid y_1,\dots,y_n)\to1$ con probabilidad 1 cuando $n\to\infty$.

**Proposición 4.18** (consistencia en el modelo beta-binomial). Con previa $\text{Beta}(a,b)$ y celdas defectuosas con probabilidad $p_0\in(0,1)$, la posterior de $p$ es consistente en $p_0$.

**Demostración · [Proposición 4.18](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-consistencia-beta).** Con $y_n$ defectuosas en $n$ celdas, la posterior es $\text{Beta}(a+y_n,\,b+n-y_n)$, de media $m_n=\frac{a+y_n}{a+b+n}$ y varianza $v_n=\frac{m_n(1-m_n)}{a+b+n+1}\le\frac{1}{4(a+b+n+1)}$. Por la ley fuerte de los grandes números ([Probabilidades avanzadas](https://aaramirez.github.io/mate-probabilidades-avanzadas/07-leyes-de-los-grandes-numeros.html)), $y_n/n\to p_0$ con probabilidad 1, y entonces $m_n\to p_0$. Fijo $\varepsilon>0$, para $n$ grande $|m_n-p_0|<\varepsilon/2$, y por la desigualdad de Chebyshev aplicada a la posterior,

$$
\Pi\bigl(|p-p_0|>\varepsilon\mid y\bigr)\le\Pi\bigl(|p-m_n|>\varepsilon/2\mid y\bigr)\le\frac{4v_n}{\varepsilon^2}\le\frac{1}{\varepsilon^2(a+b+n+1)}\to0 .\ \blacksquare
$$

∎

El caso general tiene dos teoremas clásicos, que se enuncian sin demostración. **Doob (1949)**: si el modelo es identificable, la posterior es consistente para casi todo $\theta_0$ según la previa; el «casi todo» puede dejar fuera valores importantes. **Schwartz (1965)**: hay consistencia en $\theta_0$ si la previa da probabilidad positiva a todo entorno de $\theta_0$ en el sentido de la divergencia de Kullback-Leibler, y existen pruebas que separen $\theta_0$ de los valores lejanos. La condición sobre la previa no es un tecnicismo: es la **regla de Cromwell** (*Cromwell's rule*), que pide no dar probabilidad cero a nada que no sea imposible, porque **donde la previa vale cero, la posterior vale cero para siempre**. Si el modelo está mal especificado, la posterior se concentra en el valor del modelo más cercano a la verdad en divergencia de Kullback-Leibler (Berk, 1966). La forma de la posterior concentrada, normal y sin memoria de la previa, es el teorema de Bernstein-von Mises del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html).

**Ejemplo 4.19** (la posterior se encuentra con 0,04). Con $p_0=0{,}04$, previa $\text{Beta}(3,97)$ y celdas simuladas con NumPy y semilla 2026, la posterior después de 50, 300, 1000 y 5000 celdas tiene medias 0,0267, 0,0350, 0,0327 y 0,0365, y desviaciones típicas 0,0131, 0,0092, 0,0054 y 0,0026. Con 5000 celdas (183 defectuosas) el intervalo del 95 % es (0,0315; 0,0418): contiene a 0,04. La media se acerca a 0,04 de manera irregular, porque sigue a los datos, pero la desviación baja como $1/\sqrt n$, sin vueltas.

*Diagrama: **Consistencia de la posterior.** La previa Beta(3, 97) y las posteriores después de 50, 300, 1000 y 5000 celdas simuladas con tasa 0,04: cada una más angosta y más cerca de la línea discontinua de la tasa verdadera.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-diagrama-10))

> **Laboratorio interactivo: Consistencia: con una semilla fija, agrega datos y mira la posterior concentrarse en el valor verdadero; cambia la semilla y repite**
>
> Elige la tasa verdadera y agrega celdas de 50 en 50, de 1000 en 1000 o con la animación hasta 10 000. Arriba, la previa y la posterior con la tasa verdadera; abajo, la media posterior y su intervalo del 95 % contra el número de celdas en escala logarítmica. Marca «previa cortada en 0,03» y pon la tasa verdadera en 0,05: ¿llega la posterior?
>
> Cada celda simulada es defectuosa con probabilidad p (semilla de la lectura). Con la previa cortada, la posterior nunca pone probabilidad donde la previa puso cero: si la verdad está ahí, ningún número de datos la alcanza.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#04-lab-5

> **En la práctica.** **Decidir con pérdidas asimétricas.** La pérdida lineal asimétrica es la *pinball loss* del pronóstico de demanda y de inventarios: `mean_pinball_loss` de scikit-learn, la regresión cuantílica de `statsmodels` (`QuantReg`) y la opción `objective="quantile"` de LightGBM entrenan modelos para el cuantil que pide el costo, como el 0,8 de la fábrica. Las pruebas A/B bayesianas de muchos productos digitales detienen el experimento cuando la **pérdida esperada** de elegir la variante que va ganando cae por debajo de un umbral, en lugar de esperar un valor p. En confiabilidad, la reserva de garantías y el inventario de repuestos se fijan con cuantiles de la posterior de la tasa de fallas. Y la contracción de Stein vive en los modelos jerárquicos con que se estiman tasas de muchas plantas, tiendas o regiones a la vez.

## Ejercicios

**Ejercicio 4.1** ★☆☆. Con la posterior $\text{Beta}(15,385)$, ¿qué cuantil es el estimador de Bayes si sobrestimar cuesta el triple que subestimar?

**Pista.** $q=k_u/(k_u+k_o)$ con $k_u=1$, $k_o=3$.

**Solución.** $q=1/4$: el cuantil 0,25 de la posterior. Si pasarse es más caro, conviene quedarse por debajo de la mediana.

**Ejercicio 4.2** ★☆☆. Calcula el MAP y la media posterior de $p$ con previa uniforme y 12 defectuosas en 300.

**Pista.** La posterior es $\text{Beta}(13,289)$.

**Solución.** MAP $=12/300=0{,}04$, la máxima verosimilitud; media $13/302=0{,}0430$.

**Ejercicio 4.3** ★★☆. Calcula el riesgo cuadrático de $\delta_c=(y+c)/(n+2c)$ y comprueba que con $c=\sqrt n/2$ es constante.

**Pista.** Varianza $np(1-p)/(n+2c)^2$, sesgo $c(1-2p)/(n+2c)$.

**Solución.** $R=\frac{np(1-p)+c^2(1-2p)^2}{(n+2c)^2}$. Como $(1-2p)^2=1-4p(1-p)$, el numerador es $c^2+(n-4c^2)p(1-p)$, constante si $c^2=n/4$. Entonces $R=\frac{n/4}{(n+\sqrt n)^2}$: 0,00835 con $n=20$.

**Ejercicio 4.4** ★★☆. Demuestra que el riesgo de Bayes del estimador de Bayes con pérdida cuadrática es la esperanza, según la marginal, de la varianza posterior.

**Pista.** Usa la demostración de [Teorema 4.4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-fubini) y el punto 1 de [Teorema 4.6](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-estimadores).

**Solución.** $r(\pi,\delta^\pi)=\int\rho(\delta^\pi(y)\mid y)\,m(y)\,dy$, y con la media posterior $\rho$ vale $\operatorname{Var}(\theta\mid y)$. Así $r=E_m[\operatorname{Var}(\theta\mid Y)]$.

**Ejercicio 4.5** ★★☆. Con la previa de Laplace $\pi(\mu)\propto e^{-|\mu-12|/b}$ para la autonomía media y $\sigma$ conocida, escribe el criterio que minimiza el MAP. ¿Qué cambia respecto de [(4.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#eq:bay04-map-normal)?

**Pista.** $-2\sigma^2\log\pi(\mu)=\frac{2\sigma^2}{b}|\mu-12|$.

**Solución.** $\sum(y_i-\mu)^2+\lambda|\mu-12|$ con $\lambda=2\sigma^2/b$. La derivada es $-2n(\bar y-\mu)+\lambda\operatorname{signo}(\mu-12)$: si $|\bar y-12|\le\lambda/(2n)$ el MAP es exactamente 12; si no, es $\bar y$ movido $\lambda/(2n)$ hacia 12. Es el umbral suave del *lasso*, que el cap. 9 desarrolla.

**Ejercicio 4.6** ★★☆. Con $k=20$ y $\theta=0$, calcula el riesgo de James-Stein hacia el cero. Usa que $\|X\|^2\sim\chi^2_k$ y $E[1/\chi^2_k]=1/(k-2)$.

**Pista.** Sustituye en el teorema [Teorema 4.15](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html#bay04-james-stein).

**Solución.** $R=k-(k-2)^2/(k-2)=k-(k-2)=2$, contra 20 del estimador por separado: diez veces menos. Lejos del origen la ganancia se achica, porque $E[1/\|X\|^2]\to0$.

**Ejercicio 4.7** ★★★. Demuestra que con la pérdida ponderada $\mathcal L(\theta,a)=w(\theta)(a-\theta)^2$, $w>0$, el estimador de Bayes es $E[w(\theta)\theta\mid y]/E[w(\theta)\mid y]$. ¿Qué sale para $p$ con $w(p)=1/(p(1-p))$ y posterior $\text{Beta}(\alpha,\beta)$?

**Pista.** Deriva $\rho(a)=E[w(\theta)(a-\theta)^2\mid y]$ respecto de $a$.

**Solución.** $\rho'(a)=2E[w(\theta)(a-\theta)\mid y]=0$ da $a=E[w\theta\mid y]/E[w\mid y]$. Con $w=1/(p(1-p))$, las dos esperanzas son cocientes de funciones beta y queda $(\alpha-1)/(\alpha+\beta-2)$, la moda: con $\text{Beta}(13,289)$ (previa uniforme), $12/300$, la máxima verosimilitud.

**Ejercicio 4.8** ★★★. Muestra que la proporción $y/n$ no es el estimador de Bayes, con pérdida cuadrática, de ninguna previa propia sobre $(0,1)$ que dé probabilidad positiva a todo intervalo.

**Pista.** Si lo fuera, con $y=0$ la media posterior sería 0.

**Solución.** Con $y=0$, la posterior es proporcional a $(1-p)^n\pi(p)$, que da probabilidad positiva a todo intervalo de $(0,1)$; su media es estrictamente positiva, y no puede ser $0/n=0$. Por eso la admisibilidad de $y/n$ necesita otro argumento (el límite de las $\text{Beta}(\varepsilon,\varepsilon)$, o el método de Blyth).

## Con la IA

### Prompt para la IA: ¿Qué número reporto?

```
Te voy a describir una decisión de mi trabajo que depende de un número incierto (un pronóstico de demanda, una tasa de fallas, un tiempo de entrega) y qué pasa si me quedo corto o me paso. Ayúdame a escribir la pérdida, a estimar el cociente entre los dos costos y a decir qué cuantil de mi distribución debería reportar. Pregúntame lo que falte.
```

### Prompt para la IA: Revisa mi demostración del cuantil

```
Te voy a pasar mi demostración de que el estimador de Bayes con pérdida lineal asimétrica es el cuantil k_u/(k_u + k_o) de la posterior. Revisa cómo escribí la pérdida esperada, la derivada y el argumento de convexidad. Señala el primer error sin darme la demostración completa.
```

## La idea clave

La teoría de la decisión separa lo que se sabe (la posterior) de lo que cuesta equivocarse (la pérdida). Con la pérdida cuadrática el mejor número es la media; con la absoluta, la mediana; con la 0-1, la moda, y con una pérdida asimétrica, un cuantil: la fábrica, que paga cuatro veces más por quedarse corta, debe reportar 0,0452 y no 0,0375. El MAP es máxima verosimilitud penalizada por el logaritmo de la previa, pero depende de la escala. Los estimadores de Bayes son admisibles; el de máxima verosimilitud de tres o más medias no lo es, y contraerlas hacia una media común, como James-Stein, baja el error total aunque pueda perjudicar a la planta distinta. Con datos suficientes la posterior se concentra en la verdad, si la previa no la excluyó. **El estimador bayesiano no es un número, es una decisión: cambia con la pérdida que se quiere evitar.**

## Pruébate

### Pruébate

- **¿Qué diferencia hay entre el riesgo frecuentista y el riesgo de Bayes?**
  Respuesta: El frecuentista es una función de $\theta$ (promedia sobre los datos); el de Bayes es un número (promedia además sobre $\theta$ con la previa).
- **¿Qué estimador minimiza la pérdida absoluta?**
  Respuesta: La mediana posterior.
- **Si subestimar cuesta 4 y sobrestimar 1, ¿qué cuantil se reporta?**
  Respuesta: El cuantil 0,8; con la posterior de la fábrica, 0,0452.
- **¿Qué es el MAP con una previa uniforme?**
  Respuesta: El estimador de máxima verosimilitud.
- **¿Admisible quiere decir bueno?**
  Respuesta: No: el estimador constante 0,03 es admisible y casi siempre es malo; admisible solo quiere decir que ningún otro lo domina.
- **¿Desde qué dimensión es inadmisible el estimador de máxima verosimilitud de una media normal?**
  Respuesta: Desde $k=3$.
- **¿Qué dice la regla de Cromwell?**
  Respuesta: Que no se dé probabilidad previa cero a nada que no sea imposible, porque la posterior nunca la recupera.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué hicieron Efron y Morris con los promedios de bateo de 18 jugadores de béisbol en 1970 y qué mostraron sobre James-Stein?
   Pista: busca «Efron Morris 1975 baseball James-Stein».
2. ¿Qué es el método de Blyth para probar que un estimador es admisible?
   Pista: busca «Blyth's method admissibility».
3. ¿Qué es el problema del vendedor de periódicos (*newsvendor*) y qué cuantil resuelve?
   Pista: busca «newsvendor problem critical fractile».
4. ¿Qué es la función de pérdida LINEX (*linear-exponential*, lineal-exponencial) de Varian y por qué se usa en estimación de costos?
   Pista: busca «LINEX loss function Varian Zellner».
5. ¿Qué mostraron Diaconis y Freedman sobre la inconsistencia de las posteriores en modelos no paramétricos?
   Pista: busca «Diaconis Freedman 1986 consistency of Bayes estimates».

## Para saber más

### Para saber más

- [Bayes estimator](https://en.wikipedia.org/wiki/Bayes_estimator) · estimadores de Bayes, riesgo y pérdidas comunes, en inglés
- [Loss function](https://en.wikipedia.org/wiki/Loss_function) · funciones de pérdida en estadística y en decisión, en inglés
- [Admissible decision rule](https://en.wikipedia.org/wiki/Admissible_decision_rule) · admisibilidad y el teorema de la clase completa, en inglés
- [James–Stein estimator](https://en.wikipedia.org/wiki/James%E2%80%93Stein_estimator) · el estimador, su riesgo y su versión hacia la media, en inglés
- [Maximum a posteriori estimation](https://en.wikipedia.org/wiki/Maximum_a_posteriori_estimation) · el MAP y su relación con la regularización, en inglés
- [mean_pinball_loss en scikit-learn](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.mean_pinball_loss.html) · la pérdida lineal asimétrica en aprendizaje automático, en inglés
- [Cromwell's rule](https://en.wikipedia.org/wiki/Cromwell%27s_rule) · por qué no se da probabilidad cero a lo posible, en inglés

---

# Intervalos creíbles y la asintótica de la posterior

*Después de seis lotes, la fábrica tiene la posterior Beta(15, 385) para su tasa de celdas defectuosas, y la jefatura pregunta lo de siempre: ¿entre qué valores está? La respuesta bayesiana se lee como todo el mundo quisiera leer un intervalo de confianza: con probabilidad 0,95, la tasa está entre 0,0212 y 0,0582, dado lo observado. Este capítulo construye esos intervalos (el de colas iguales y el de máxima densidad, que es el más corto), los compara con los de Inferencia estadística, aproxima la posterior por una normal con el método de Laplace, enuncia el teorema de Bernstein-von Mises, que explica por qué con muchos datos los dos mundos coinciden, y pasa a varias dimensiones, donde la región creíble es una elipse y no un rectángulo.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html) resumió la posterior en un número: la media, la mediana, la moda o el cuantil que pedía la pérdida. Un número solo no dice cuánto se sabe. Este capítulo resume la posterior en un **conjunto** de valores y le pone una probabilidad. Usa la posterior Beta(15, 385) de los seis lotes del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), la gamma de las fallas del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) y, al final, los coeficientes de una regresión.

## El intervalo creíble: probabilidad posterior del parámetro

> **Imagínalo así.** Un pescador mira el sonar y dice: «el cardumen está entre la boya roja y la verde, estoy 95 % seguro». Habla del cardumen de hoy, con lo que vio hoy. Otro pescador, más prudente, dice: «mi método de poner boyas acierta 95 de cada 100 días». Habla de su método, no del cardumen. El primero da un **intervalo creíble**; el segundo, uno de confianza. Los dos pueden poner las boyas en el mismo lugar, pero no afirman lo mismo.

**Observación 5.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio de Inferencia estadística, probó seis lotes de 50 celdas y encontró 2, 1, 3, 1, 2 y 3 defectuosas: 12 de 300. Con su previa $\text{Beta}(3,97)$, «la experiencia dice 3 %, con el peso de 100 celdas», la posterior de la proporción de defectuosas $p$ es $\text{Beta}(15,385)$, de media 0,0375 ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Las 60 fallas diarias de la línea dan la posterior $\text{Gamma}(132,62)$ para la tasa $\lambda$ de fallas por día, con forma y tasa ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 5.2** (conjunto creíble). Sea $\pi(\theta\mid y)$ la posterior de $\theta\in\Theta$. Un **conjunto creíble** (*credible set*) de nivel $1-\alpha$ es un conjunto $C(y)\subseteq\Theta$ con

$$
\Pi\bigl(\theta\in C(y)\mid y\bigr)=\int_{C(y)}\pi(\theta\mid y)\,d\theta\ \ge\ 1-\alpha .\tag{5.1}
$$

Si $\Theta\subseteq\mathbb R$ y $C(y)$ es un intervalo, se llama **intervalo creíble** (*credible interval*). En R se dice también intervalo de probabilidad posterior.

La probabilidad de [(5.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-creible) es sobre $\theta$, con los datos fijos: es la que se calcula con la posterior. Con una posterior continua se pide la igualdad; con una discreta, el «$\ge$» permite llegar al nivel aunque no se pueda exactamente.

Un ejemplo y un contraejemplo. Para la fábrica, $(0{,}0212;\ 0{,}0582)$ es un intervalo creíble del 95 %: la posterior pone 2,5 % de su masa a cada lado. El intervalo $(0{,}0212;\ 1)$ también tiene al menos 95 %, pero no sirve para nada: la definición se cumple con conjuntos enormes, y hace falta un criterio para elegir, que es la sección siguiente. Y el intervalo de Wald de Inferencia, $(0{,}0178;\ 0{,}0622)$ con los mismos 12 en 300, **no** es un intervalo creíble de nada mientras no se diga con qué previa: su 95 % es otra cosa, una propiedad del método.

La ganancia práctica es que la posterior contesta directamente las preguntas que se hacen. «¿Qué tan probable es que la tasa supere la nominal de 3 %?»: $P(p>0{,}03\mid y)=0{,}7775$. «¿Cuál es una cota superior creíble?»: el cuantil 0,95 de la posterior, $0{,}0543$, da el intervalo unilateral $(0;\ 0{,}0543)$ con 95 %. Ninguna de las dos frases tiene traducción directa al lenguaje de los intervalos de confianza, donde $p$ no tiene probabilidad.

*Diagrama: **El intervalo creíble como un área.** La posterior Beta(15, 385) con el 95 % central sombreado, de 0,0212 a 0,0582, y la línea de la tasa nominal 0,03: a su derecha queda el 77,75 % del área, la probabilidad posterior de que la tasa supere lo nominal.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-1))

## Intervalo de colas iguales e intervalo de máxima densidad (HPD)

Hay infinitos intervalos con 95 %: basta elegir cuánto se deja fuera por la izquierda, $c\in[0;\ 0{,}05]$, y tomar $[q_c,\ q_{c+0{,}95}]$, con $q_u$ el cuantil $u$ de la posterior. Dos elecciones son las usuales.

**Definición 5.3** (intervalo de colas iguales). El **intervalo de colas iguales** (*equal-tailed interval*, ETI) de nivel $1-\alpha$ es $[q_{\alpha/2},\ q_{1-\alpha/2}]$: deja $\alpha/2$ de probabilidad posterior por cada lado.

**Definición 5.4** (región de máxima densidad posterior). La **región de máxima densidad posterior** (*highest posterior density region*, HPD) de nivel $1-\alpha$ es

$$
C_k=\{\theta:\ \pi(\theta\mid y)\ge k\},\tag{5.2}
$$

con $k$ el mayor número tal que $\Pi(C_k\mid y)\ge1-\alpha$. Cuando es un intervalo, se llama intervalo HPD o **intervalo de máxima densidad** (*highest density interval*, HDI, en ArviZ).

La idea es la de un nivel de agua: se baja una recta horizontal sobre la densidad hasta que lo que queda por encima encierra el 95 %. Todo punto de dentro es más creíble, en densidad, que cualquiera de fuera. Un contraejemplo de que los dos intervalos coincidan siempre: con un solo lote, una defectuosa en 50 y previa uniforme, la posterior es $\text{Beta}(2,50)$; el de colas iguales es $(0{,}0048;\ 0{,}1045)$ y su extremo izquierdo tiene densidad 9,65 contra 1,19 del derecho, así que hay valores fuera, cerca de 0,003, más creíbles que valores dentro, cerca de 0,10. El HPD es $(0{,}0009;\ 0{,}0901)$, un 10,5 % más corto.

*Diagrama: **Colas iguales contra HPD en una posterior asimétrica.** La posterior Beta(2, 50) con el corte horizontal que define el HPD: toca la curva en sus dos extremos. Debajo, las dos barras: colas iguales (0,0048; 0,1045) y HPD (0,0009; 0,0901), más corto porque no gasta probabilidad en la cola larga.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-2))

**Teorema 5.5** (el HPD es el intervalo más corto). Sea la posterior continua y **unimodal** con densidad $f$ (creciente hasta la moda y decreciente después). Entre todos los intervalos $[a,b]$ con $\int_a^bf=1-\alpha$, el de menor longitud cumple $f(a)=f(b)$ y contiene a la moda, y coincide con el intervalo HPD.

La idea: si un extremo tiene más densidad que el otro, correr el intervalo hacia ese lado gana masa más rápido de lo que la pierde, y con la masa sobrante se puede acortar.

**Demostración · [Teorema 5.5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-corto).** Sea $F$ la función de distribución de la posterior. Todo intervalo con masa $1-\alpha$ es $[a,b(a)]$ con $F(b(a))=F(a)+1-\alpha$, para $a$ en $[a_0,a_1]$, con $a_0=F^{-1}(0)$ el extremo inferior del soporte y $a_1=F^{-1}(\alpha)$. Derivando la identidad, $f(b)\,b'(a)=f(a)$, así que la longitud $L(a)=b(a)-a$ tiene derivada

$$
L'(a)=\frac{f(a)}{f(b(a))}-1=\frac{f(a)-f(b(a))}{f(b(a))}.
$$

Si $f(a)<f(b)$, $L$ decrece: conviene correr el intervalo a la derecha. Si $f(a)>f(b)$, $L$ crece: conviene correrlo a la izquierda. Falta ver que el signo cambia una sola vez. Sea $m$ la moda. Cuando $a$ crece, $b(a)$ también crece. Mientras $b(a)\le m$, los dos extremos están en la parte creciente y $f(a)<f(b)$; cuando $a\ge m$, los dos están en la decreciente y $f(a)>f(b)$. En el tramo intermedio, $a<m<b(a)$, la función $f(a)$ es creciente en $a$ y $f(b(a))$ es decreciente en $a$, así que $f(a)-f(b(a))$ es creciente y cruza el cero a lo sumo una vez. Entonces $L$ baja y luego sube, y su mínimo está donde $f(a)=f(b)$, con $a<m<b$ (si el cruce no ocurre, el mínimo está en un borde, como cuando la moda es 0 y el intervalo es $[0,q_{1-\alpha}]$).

Queda ver que ese intervalo es el HPD. Con $k=f(a)=f(b)$ y $f$ unimodal, $\{f\ge k\}=[a,b]$: dentro, la densidad está por encima de $k$ porque la moda está entre $a$ y $b$, y fuera está por debajo. Ese conjunto tiene masa $1-\alpha$, así que es el $C_k$ de [(5.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-hpd). $\blacksquare$

∎

En varias dimensiones el resultado se generaliza sin la unimodalidad: entre todos los conjuntos con masa $1-\alpha$, la región HPD es la de menor volumen. La demostración es la misma idea del nivel de agua: cambiar un poco de volumen donde la densidad está bajo $k$ por la misma masa donde está sobre $k$ siempre ahorra volumen.

*Diagrama: **La demostración y la región en dos tramos.** Izquierda: un intervalo del 80 % con un extremo alto y otro bajo; correrlo hacia el alto lo acorta, hasta que las dos densidades se igualan. Derecha: una posterior bimodal, mezcla de dos betas, cuya región HPD del 90 % son dos intervalos separados: el valle del medio queda fuera.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-10))

La región HPD no siempre es un intervalo: con una posterior bimodal, que aparece con previas en mezcla ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)) o con modelos mal identificados, la región puede ser una unión de intervalos, y está bien que lo sea: dice que los valores del valle son poco creíbles.

**Proposición 5.6** (invariancia del intervalo de colas iguales). Si $g$ es estrictamente creciente y $[q_{\alpha/2},q_{1-\alpha/2}]$ es el intervalo de colas iguales de $\theta$, entonces $[g(q_{\alpha/2}),g(q_{1-\alpha/2})]$ es el de colas iguales de $\eta=g(\theta)$. El HPD no tiene esta propiedad.

**Demostración · [Proposición 5.6](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-invariancia).** Como $g$ es creciente, $P(\eta\le g(q)\mid y)=P(\theta\le q\mid y)$, así que los cuantiles de $\eta$ son las imágenes de los de $\theta$. Para el HPD basta un contraejemplo: la densidad de $\eta$ es $\pi(g^{-1}(\eta)\mid y)\,|dg^{-1}/d\eta|$, y el jacobiano cambia qué puntos tienen densidad alta. Con la posterior Beta(15, 385), el HPD de $p$ es $(0{,}0199;\ 0{,}0564)$, mientras que el HPD de $\text{logit}\,p$, devuelto a la escala de $p$, es $(0{,}0217;\ 0{,}0593)$. $\blacksquare$

∎

Por eso hay quien prefiere el de colas iguales: se explica fácil, no depende de la parametrización y sus extremos son cuantiles, que salen con `ppf` en SciPy o con `qbeta` en R. El HPD gana cuando la posterior es muy asimétrica o multimodal, y es lo que calcula `az.hdi` de ArviZ. Con la posterior de la fábrica casi no hay diferencia: colas iguales $(0{,}0212;\ 0{,}0582)$, de largo 0,0370, y HPD $(0{,}0199;\ 0{,}0564)$, de largo 0,0365. El HPD deja 1,55 % a la izquierda y 3,45 % a la derecha.

> **Laboratorio interactivo: Sobre una posterior asimétrica, ajusta el intervalo de colas iguales y el HPD al mismo 95 % y compara sus longitudes**
>
> Elige los datos y la previa, y mueve «Probabilidad que dejas a la izquierda»: el intervalo $[q_c,\ q_{c+0{,}95}]$ siempre tiene 95 %. La primera gráfica marca la altura de la densidad en cada extremo; la segunda dibuja el largo del intervalo según $c$, con el punto de las colas iguales y el mínimo. Parte de un lote con una defectuosa en 50 y previa uniforme, busca el más corto a mano y compruébalo con «El más corto (HPD)». Luego carga la fábrica: con 300 celdas la posterior es casi simétrica y la curva del largo, casi plana.
>
> Todos los intervalos de la forma [cuantil c, cuantil c + 0,95] tienen el 95 % de la probabilidad. Mueve c y mira el largo: el más corto es aquel cuyos dos extremos tienen la misma densidad.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-1

*Diagrama: **Cómo calcular un intervalo creíble.** Si la posterior tiene fórmula, cuantiles exactos para las colas y una minimización para el HPD; si solo hay muestras, cuantiles empíricos y la ventana más corta entre las muestras ordenadas. Si no es unimodal, la región HPD es una unión; si hay varios parámetros, una región conjunta.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-3))

Con muestras $\theta^{(1)},\dots,\theta^{(S)}$ de la posterior, que es lo que dan los métodos del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html), el HPD sale ordenando las muestras y buscando la ventana más corta que contiene $\lfloor0{,}95S\rfloor$ de ellas. Es una aproximación, consistente cuando $S$ crece, y es exactamente lo que hace `az.hdi`.

### Práctica (en la terminal): El HPD a partir de muestras de una gamma, con NumPy

Vas a calcular el intervalo más corto que contiene el 95 % de 100 000 muestras de varias gammas, entre ellas la posterior de las fallas, y compararlo con los cuantiles 2,5 % y 97,5 %. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `hpd_gamma.py` en la carpeta.

```
"""El intervalo más corto (HPD) a partir de muestras de una gamma, comparado con el de colas iguales.

Uso: python hpd_gamma.py   (en la carpeta estadistica-bayesiana, con el entorno activado)
"""
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from celdas import cargar

rng = np.random.default_rng(2026)
S = 100_000

def hpd(muestras, nivel=0.95):
    """El intervalo más corto que contiene la fracción `nivel` de las muestras."""
    x = np.sort(muestras)
    k = int(np.floor(nivel * len(x)))      # cuántas muestras deja dentro cada intervalo candidato
    largos = x[k:] - x[:-k]                # todos los intervalos [x_i, x_{i+k}]
    i = np.argmin(largos)
    return x[i], x[i + k]

d = cargar("fallas")
forma, tasa = 5 + d.fallas.sum(), 2 + len(d)          # previa Gamma(5, 2) -> Gamma(132, 62)
casos = {"Gamma(132, 62): las 60 fallas": (forma, tasa),
         "Gamma(9, 3): solo el día 1": (5 + d.fallas.iloc[0], 3),
         "Gamma(2, 1)": (2, 1),
         "Gamma(1,2; 1)": (1.2, 1)}

fig, ejes = plt.subplots(2, 2, figsize=(10, 6.5))
print(f"{'posterior':32s} {'colas iguales':>18s} {'HPD':>18s}  HPD/colas  asimetría")
for (nombre, (a, b)), ax in zip(casos.items(), ejes.ravel()):
    m = rng.gamma(a, 1 / b, S)                         # NumPy usa forma y escala = 1/tasa
    lo, hi = np.quantile(m, [0.025, 0.975])
    h_lo, h_hi = hpd(m)
    asim = 2 / np.sqrt(a)                              # coeficiente de asimetría de la gamma
    print(f"{nombre:32s} ({lo:6.3f}; {hi:6.3f})  ({h_lo:6.3f}; {h_hi:6.3f})"
          f"   {(h_hi - h_lo) / (hi - lo):6.3f}     {asim:5.2f}")
    ax.hist(m, bins=120, density=True, color="0.8")
    xs = np.linspace(0, np.quantile(m, 0.999), 400)
    ax.plot(xs, stats.gamma(a, scale=1 / b).pdf(xs), color="C2")
    ax.axvspan(lo, hi, ymin=0, ymax=0.06, color="C0", label="colas iguales")
    ax.axvspan(h_lo, h_hi, ymin=0.08, ymax=0.14, color="C1", label="HPD")
    ax.set_title(nombre, fontsize=10)
ejes[0, 0].legend()
exacta = stats.gamma(forma, scale=1 / tasa)
print("Exacto con SciPy, Gamma(132, 62): colas",
      np.round(exacta.ppf([0.025, 0.975]), 4))
plt.tight_layout()
plt.savefig("hpd_gamma.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python hpd_gamma.py
```

**Qué observar:** con las 60 fallas, la posterior Gamma(132, 62) es casi simétrica (asimetría 0,17): colas iguales (1,781; 2,507) y HPD (1,770; 2,493), con un cociente de largos de 0,996. Con solo el primer día, Gamma(9, 3), el cociente baja a 0,974; con Gamma(2, 1), a 0,883, y con Gamma(1,2; 1), cuya asimetría es 1,83, a 0,837: el HPD arranca en 0 y es 16 % más corto. Cuanto más asimétrica la posterior, más gana el HPD. Los cuantiles de las muestras coinciden con los exactos de SciPy, (1,7813; 2,5073), en la tercera cifra; `az.hdi(m, prob=0.95)` de ArviZ hace la misma búsqueda y da prácticamente el mismo HPD.

## Comparación con el intervalo de confianza: qué afirma cada uno (los intervalos clásicos están en Inferencia estadística)

Un **intervalo de confianza** (*confidence interval*) es un procedimiento $C(Y)$ con $P_\theta(\theta\in C(Y))\ge1-\alpha$ **para todo** $\theta$: la probabilidad es sobre la muestra $Y$, con $\theta$ fijo. Su construcción, por pivotes o por inversión de pruebas, está en [Inferencia, cap. 6](https://aaramirez.github.io/mate-inferencia/06-intervalos-de-confianza.html). Un intervalo creíble invierte los papeles: fija $y$ y reparte la probabilidad sobre $\theta$.

*Diagrama: **Qué afirma cada intervalo.** Izquierda: veinte intervalos de Clopper-Pearson de veinte muestras simuladas con $p=0{,}04$ fija; en esta tanda los veinte la cruzan, y la garantía es del método: a la larga, al menos 95 de cada 100. Derecha: una sola muestra y la posterior Beta(15, 385), con el 95 % de su área entre 0,0212 y 0,0582; la frase es sobre $p$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-5))

Con los 12 en 300 de la fábrica, los dos mundos dan números muy parecidos cuando la previa no informa: el creíble con previa uniforme, $(0{,}0232;\ 0{,}0686)$, y el de Jeffreys, $(0{,}0220;\ 0{,}0667)$, quedan cerca del de Wilson, $(0{,}0230;\ 0{,}0686)$, y del de Clopper-Pearson, $(0{,}0208;\ 0{,}0688)$. El de la previa de la fábrica, $(0{,}0212;\ 0{,}0582)$, es más angosto y está corrido hacia 0,03, porque suma la experiencia de 100 celdas a los datos. Con los primeros cuatro lotes, las 7 en 200 de Inferencia, la posterior es Beta(10, 290) y su intervalo, $(0{,}0162;\ 0{,}0564)$, frente al Clopper-Pearson $(0{,}0142;\ 0{,}0708)$ que se calculó allí.

*Diagrama: **Siete intervalos para 12 en 300.** Los creíbles (Beta(3, 97) con colas iguales y HPD, Jeffreys, uniforme) y los de confianza (Clopper-Pearson, Wilson, Wald) sobre el mismo eje. Los de previa no informativa se parecen a Wilson y Clopper-Pearson; el de la fábrica es más angosto; Wald está corrido a la izquierda.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-4))

En un caso los dos coinciden exactamente.

**Proposición 5.7** (previa plana y media normal). Sean $y_1,\dots,y_n$ independientes $N(\mu,\sigma^2)$ con $\sigma$ conocida y previa plana $\pi(\mu)\propto1$. La posterior es $\mu\mid y\sim N(\bar y,\sigma^2/n)$ y el intervalo creíble de colas iguales es $\bar y\pm z_{\alpha/2}\,\sigma/\sqrt n$, idéntico al intervalo de confianza clásico.

**Demostración · [Proposición 5.7](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-normal).** La verosimilitud es $\prod_i\exp\{-(y_i-\mu)^2/(2\sigma^2)\}$. Como $\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\bar y-\mu)^2$ y el primer término no depende de $\mu$, la verosimilitud es proporcional a $\exp\{-n(\mu-\bar y)^2/(2\sigma^2)\}$. Con previa constante, la posterior es proporcional a lo mismo, que es el núcleo de $N(\bar y,\sigma^2/n)$, integrable, así que la previa impropia da una posterior propia. Sus cuantiles 2,5 % y 97,5 % son $\bar y\mp z_{\alpha/2}\sigma/\sqrt n$. $\blacksquare$

∎

Con $\sigma$ desconocida y la previa $\pi(\mu,\sigma)\propto1/\sigma$ ([cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html)), la marginal posterior de $\mu$ es una $t_{n-1}(\bar y,\ s/\sqrt n)$ y el intervalo creíble es el $t$ clásico. Coinciden los números, no la lectura.

¿Y la cobertura? Un intervalo creíble se puede mirar como un procedimiento más y preguntar con qué frecuencia contiene al $p$ verdadero. Como la binomial tiene $n+1$ resultados posibles, la cobertura en cada $p$ se calcula exacta, sumando $P_p(X=x)$ sobre los $x$ cuyo intervalo contiene a $p$. Con lotes de 50 celdas, el creíble con previa uniforme cubre 0,937 en $p=0{,}03$, 0,962 en $p=0{,}05$ y 0,970 en $p=0{,}10$; el de Jeffreys, 0,983, 0,885 y 0,942; Clopper-Pearson, 0,983, 0,988 y 0,970; Wald, 0,781, 0,920 y 0,879. Lawrence Brown, Tony Cai y Anirban DasGupta compararon en 2001 estas coberturas y recomendaron, para $n$ chico, el de Wilson o el creíble de Jeffreys [Brown et al., 2001]: el intervalo bayesiano con previa no informativa es también un buen intervalo de confianza.

La previa informativa cambia el balance. El creíble con Beta(3, 97) cubre 0,999 en $p=0{,}03$, donde la previa acierta, pero 0,384 en $p=0{,}10$ y 0,003 en $p=0{,}20$, donde se equivoca. No es un defecto: la posterior promete 95 % **dada la previa**, y si la fábrica cree de verdad lo que dice su previa, esa promesa se cumple en promedio sobre los $p$ que la previa considera. Lo que no promete es una garantía para cada $p$ fijo.

*Diagrama: **Cobertura frecuentista exacta con $n=50$.** Clopper-Pearson nunca baja de 0,95; los creíbles con previa uniforme y de Jeffreys oscilan alrededor de 0,95; el de Beta(3, 97) cubre casi todo cerca de 0,03 y casi nada lejos de ahí.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-6))

> **Laboratorio interactivo: Cobertura con repeticiones: simula cien experimentos con semilla y cuenta cuántos intervalos creíbles y de confianza contienen el valor verdadero, con n pequeño y grande**
>
> Elige la proporción verdadera, el tamaño de cada experimento, la previa del creíble y el intervalo de confianza. Con semilla 2026 se simulan cien experimentos: arriba, sus cien intervalos creíbles; abajo, los cien de confianza con los mismos datos; los que no contienen a $p$ salen en anaranjado. La lectura cuenta los aciertos y da la cobertura exacta. «Repetir 10 000 veces» la estima por tandas y «Otra semilla» cambia el sorteo. Compara Wald con $n=20$ y con $n=300$, y la previa de la fábrica con $p=0{,}03$ y con $p=0{,}15$.
>
> Los dos intervalos de cada columna salen de los mismos datos. Prueba la previa de la fábrica con p = 0,03 y luego con p = 0,15: la cobertura frecuentista de un intervalo creíble depende de si la previa acierta.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-3

## La aproximación de Laplace: la posterior como normal alrededor de la moda

Cuando la posterior no es conjugada, sus cuantiles no salen de una tabla. La aproximación más antigua, de Pierre-Simon Laplace (1774), reemplaza el logaritmo de la posterior por una parábola alrededor de su máximo, el máximo a posteriori (MAP, *maximum a posteriori*) del [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html).

**Proposición 5.8** (aproximación de Laplace). Sea $h(\theta)=\log\pi(\theta\mid y)$, salvo una constante, dos veces derivable, con máximo interior en $\hat\theta=\hat\theta_{\text{MAP}}$ y $H=-h''(\hat\theta)>0$. Entonces, cerca de $\hat\theta$,

$$
\pi(\theta\mid y)\approx N\bigl(\hat\theta,\ H^{-1}\bigr),\qquad\text{y en }d\text{ dimensiones}\qquad \pi(\theta\mid y)\approx N_d\bigl(\hat\theta,\ H^{-1}\bigr),\quad H=-\nabla^2h(\hat\theta).\tag{5.3}
$$

Además, si $h=n\,g$ con $g$ fija, suave y con máximo único e interior en $\hat\theta$, la integral de la posterior sin normalizar cumple

$$
\int e^{n g(\theta)}\,d\theta=e^{n g(\hat\theta)}\Bigl(\frac{2\pi}{n\,|g''(\hat\theta)|}\Bigr)^{1/2}\bigl(1+o(1)\bigr),\qquad n\to\infty .\tag{5.4}
$$

La idea: el desarrollo de Taylor de segundo orden de $h$ en su máximo no tiene término lineal, porque $h'(\hat\theta)=0$, y $e^{\text{parábola}}$ es una normal.

**Demostración · [Proposición 5.8](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-laplace).** **La forma normal.** Por Taylor, $h(\theta)=h(\hat\theta)+h'(\hat\theta)(\theta-\hat\theta)+\tfrac12h''(\hat\theta)(\theta-\hat\theta)^2+R(\theta)$, con $R(\theta)=O(|\theta-\hat\theta|^3)$ si $h'''$ es acotada cerca de $\hat\theta$. Como $\hat\theta$ es un máximo interior, $h'(\hat\theta)=0$, y queda $\pi(\theta\mid y)\propto\exp\{-\tfrac12H(\theta-\hat\theta)^2+R(\theta)\}$. Sin el resto, es el núcleo de $N(\hat\theta,H^{-1})$. En $d$ dimensiones el mismo desarrollo con el gradiente nulo y la matriz hessiana da $\exp\{-\tfrac12(\theta-\hat\theta)^\top H(\theta-\hat\theta)\}$.

**La integral.** Escribe $c=|g''(\hat\theta)|>0$ y fija $\varepsilon>0$ chico tal que, en $|\theta-\hat\theta|<\delta$, $|g''(\theta)-g''(\hat\theta)|<\varepsilon$. Por Taylor con resto de Lagrange, en ese entorno $g(\theta)-g(\hat\theta)=\tfrac12g''(\xi)(\theta-\hat\theta)^2$ está entre $-\tfrac12(c\pm\varepsilon)(\theta-\hat\theta)^2$. Con el cambio $u=\sqrt n(\theta-\hat\theta)$,

$$
\int_{|\theta-\hat\theta|<\delta}e^{n(g(\theta)-g(\hat\theta))}d\theta\ \text{ está entre }\ \frac1{\sqrt n}\int_{|u|<\delta\sqrt n}e^{-\frac12(c\pm\varepsilon)u^2}du,
$$

y las dos cotas, multiplicadas por $\sqrt n$, tienden a $\sqrt{2\pi/(c\pm\varepsilon)}$. Fuera del entorno, como el máximo es único y $g$ es continua con $g\to-\infty$ o acotada lejos de $\hat\theta$ (lo que pide que la integral exista para algún $n_0$), hay $\eta>0$ con $g(\theta)\le g(\hat\theta)-\eta$, y entonces $\int_{|\theta-\hat\theta|\ge\delta}e^{n(g-g(\hat\theta))}\le e^{-(n-n_0)\eta}\int e^{n_0(g-g(\hat\theta))}$, que es $o(1/\sqrt n)$. Juntando, $\sqrt n\,e^{-ng(\hat\theta)}\int e^{ng}$ queda entre $\sqrt{2\pi/(c+\varepsilon)}$ y $\sqrt{2\pi/(c-\varepsilon)}$ para $n$ grande, y como $\varepsilon$ es arbitrario, tiende a $\sqrt{2\pi/c}$, que es [(5.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-laplace-int). $\blacksquare$

∎

La fórmula [(5.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#eq:bay05-laplace-int) es la que el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) usa para deducir el criterio de información bayesiano (BIC, *Bayesian information criterion*): aproxima la **constante** de la posterior, no solo su forma.

**Ejemplo 5.9** (Laplace para la posterior de la fábrica). Para $\text{Beta}(a,b)$, $h(p)=(a-1)\log p+(b-1)\log(1-p)$, la moda es $\hat p=(a-1)/(a+b-2)$ y $H=(a-1)/\hat p^2+(b-1)/(1-\hat p)^2$. Con Beta(15, 385): $\hat p=14/398=0{,}0352$ y $H^{-1/2}=0{,}0092$, cerca de la desviación exacta 0,0095. El intervalo de Laplace es $(0{,}0171;\ 0{,}0533)$, frente al exacto $(0{,}0212;\ 0{,}0582)$: corrido a la izquierda, porque centra en la moda una distribución con cola derecha. Las colas son lo peor: $P(p>0{,}06\mid y)$ es 0,0177 con la beta y 0,0036 con Laplace, casi cinco veces menos; $P(p>0{,}07)$, 0,0022 contra 0,00008.

Con pocos datos es peor. Para la regla de parada del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), 3 defectuosas en 60 con previa uniforme, la posterior es Beta(4, 58), con moda 0,05 y $H^{-1/2}=0{,}0281$: la normal pone el 3,8 % de su masa en $p<0$, que es imposible. La cura es aproximar en una escala donde la posterior sea más simétrica: en $\eta=\text{logit}\,p$, la densidad es proporcional a $p^a(1-p)^b$ (el jacobiano suma uno a cada exponente), su moda es $\hat\eta=\log(a/b)$ y $H^{-1}=1/a+1/b$. Para Beta(15, 385) da $(0{,}0227;\ 0{,}0613)$ de vuelta en $p$, sin masa fuera de $(0,1)$.

*Diagrama: **Laplace para Beta(4, 58).** Arriba, el logaritmo de la densidad y su parábola de Taylor en la moda: coinciden cerca y se separan en las colas. Abajo, las densidades: la normal es simétrica, pone 3,8 % de su masa en $p<0$ y adelgaza la cola derecha.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-7))

> **Laboratorio interactivo: Aproximación de Laplace: mueve los datos y compara la normal centrada en la moda con la posterior exacta, sobre todo en las colas**
>
> Mueve las defectuosas y las celdas, y elige la previa y la escala de la aproximación. La primera gráfica superpone la posterior exacta y la de Laplace, con la masa imposible en $p<0$ sombreada; la segunda las dibuja en escala logarítmica, donde se ven las colas: la normal cae como una parábola y la beta, más despacio. La lectura compara los intervalos y cuánto deja la aproximación por encima del cuantil 97,5 % exacto. Prueba «Ninguna defectuosa»: la moda está en el borde y la aproximación en $p$ ni siquiera existe; en logit, sí.
>
> La aproximación es una parábola en el logaritmo de la densidad. Con pocos datos o con p cerca de 0 la posterior se tuerce y la normal se equivoca en las colas; en la escala logit la posterior es más simétrica y la aproximación mejora.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-4

## El teorema de Bernstein-von Mises: con muchos datos, la previa se olvida

En el laboratorio de la sección anterior se ve que, con más celdas, la posterior se vuelve una campana. No es una casualidad de la beta: es un teorema. Se enuncia aquí con sus hipótesis; la demostración completa está en el capítulo 10 de van der Vaart [van der Vaart, 1998].

**Teorema 5.10** (Bernstein-von Mises). Sean $Y_1,\dots,Y_n$ independientes con densidad $p(y\mid\theta)$, $\theta\in\Theta\subseteq\mathbb R^d$, y supón que el valor verdadero $\theta_0$ es un punto **interior** de $\Theta$; que el modelo es **regular** en $\theta_0$ (diferenciable en media cuadrática, con información de Fisher $I(\theta_0)$ definida positiva: [Inferencia, cap. 3](https://aaramirez.github.io/mate-inferencia/03-metodos-de-estimacion.html)); que es **identificable**, en el sentido de que existen pruebas que separan $\theta_0$ de $\{\|\theta-\theta_0\|\ge\varepsilon\}$ con potencia que tiende a 1, y que la previa tiene densidad **continua y positiva** en $\theta_0$. Entonces, con $\hat\theta_n$ un estimador eficiente (por ejemplo, el de máxima verosimilitud),

$$
\Bigl\|\ \Pi(\cdot\mid Y_1,\dots,Y_n)\ -\ N_d\bigl(\hat\theta_n,\ \tfrac1nI(\theta_0)^{-1}\bigr)\Bigr\|_{\text{TV}}\ \longrightarrow\ 0\tag{5.5}
$$

en probabilidad bajo $\theta_0$, donde $\|\cdot\|_{\text{TV}}$ es la distancia de variación total.

La idea: la log-verosimilitud crece como $n$ y la log-previa no cambia; cerca de $\theta_0$, la primera es aproximadamente una parábola de curvatura $nI(\theta_0)$ centrada en el estimador de máxima verosimilitud (EMV, *maximum likelihood estimator*), con normalidad asintótica local, y la previa, continua, es casi constante en un entorno de ancho $1/\sqrt n$. El nombre viene de Serguéi Bernstein (1917) y Richard von Mises (1931); la versión moderna con estas hipótesis es de Lucien Le Cam.

**Corolario 5.11** (los creíbles son asintóticamente de confianza). Bajo las hipótesis del teorema, el intervalo creíble de colas iguales para una coordenada $\theta_j$ difiere de $\hat\theta_{n,j}\pm z_{\alpha/2}\sqrt{[I(\theta_0)^{-1}]_{jj}/n}$ en $o_P(1/\sqrt n)$, y su cobertura frecuentista tiende a $1-\alpha$.

**Demostración · [Corolario 5.11](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-bvm-cob).** La distancia de variación total acota la diferencia entre las probabilidades de cualquier conjunto, así que las funciones de distribución marginales de la posterior y de la normal difieren uniformemente en $o_P(1)$. Como la normal límite tiene densidad acotada inferiormente cerca de sus cuantiles, en la escala $\sqrt n(\theta_j-\hat\theta_{n,j})$ sus cuantiles se mueven en $o_P(1)$, es decir, los de $\theta_j$ en $o_P(1/\sqrt n)$. El intervalo de Wald basado en $\hat\theta_n$ tiene cobertura que tiende a $1-\alpha$ por la normalidad asintótica del EMV, y un cambio de $o_P(1/\sqrt n)$ en los extremos no cambia ese límite (lema de Slutsky). $\blacksquare$

∎

Con la fábrica y $\hat p=0{,}04$ fija, tres previas muy distintas, la de la fábrica Beta(3, 97), la uniforme y una pesimista Beta(20, 80) de media 0,20, dan medias posteriores 0,0333, 0,0577 y 0,1467 con 50 celdas; 0,0375, 0,0430 y 0,0800 con 300, y 0,0397, 0,0403 y 0,0452 con 3000. Con 3000 celdas los tres intervalos y el de Wald, $(0{,}0330;\ 0{,}0470)$, casi se superponen. La pesimista es la que más tarda: pesa como 100 celdas que vieron 20 defectuosas, y hay que juntar muchas más para que se diluya.

*Diagrama: **Bernstein-von Mises en tres paneles.** Con $\hat p=0{,}04$ y 50, 300 y 3000 celdas, las posteriores de tres previas y la normal $N(\hat p,\hat p(1-\hat p)/n)$. Con 50 están separadas; con 3000 son casi una sola curva.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-8))

Las hipótesis no son decoración. El teorema **falla** si $\theta_0$ está en el borde (una tasa de defectos exactamente 0, una varianza de un efecto aleatorio igual a 0, como en el [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html)); si el modelo no es identificable (dos parámetros que solo entran sumados); si la previa da probabilidad cero a un entorno de $\theta_0$; si la dimensión crece con $n$, como en los modelos con un parámetro por planta, y en modelos no paramétricos, donde Diaconis y Freedman (1986) mostraron posteriores inconsistentes. Y es asintótico: no dice cuántos datos bastan. La consistencia de la posterior, que la posterior se concentre en $\theta_0$ (Doob, Schwartz), es la base y está en el [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html).

> **Laboratorio interactivo: Aumenta n y mira cómo la posterior se vuelve normal y su intervalo coincide con el de confianza**
>
> Mueve el número de celdas (en escala logarítmica, de 10 a 10 000) y la proporción observada, y elige la previa. La gráfica dibuja la previa a escala, la posterior y la normal de Bernstein-von Mises, y debajo tres barras: el intervalo creíble, Clopper-Pearson y Wald. La lectura da la distancia de variación total entre la posterior y la normal y cuánto se separan los extremos del creíble y del de confianza. Pulsa «Multiplicar n por 10» varias veces con la previa pesimista.
>
> Con n chico la previa manda y el intervalo creíble se separa del de confianza; al multiplicar n por 10 la posterior se angosta como 1/√n, se vuelve simétrica y su intervalo se pega a los clásicos. Prueba la previa pesimista: necesita más datos para olvidarse.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-2

## Regiones creíbles en varias dimensiones

Con dos o más parámetros, la pregunta «¿qué valores son creíbles?» es sobre pares, no sobre cada coordenada por separado. Un rectángulo hecho con dos intervalos marginales del 95 % tiene, en general, **menos** de 95 % de probabilidad conjunta, y deja fuera zonas creíbles mientras acepta esquinas que no lo son.

**Proposición 5.12** (región HPD de una posterior normal). Si $\theta\mid y\sim N_d(m,\Sigma)$ con $\Sigma$ definida positiva, la región HPD de nivel $1-\alpha$ es el elipsoide

$$
C=\bigl\{\theta:\ (\theta-m)^\top\Sigma^{-1}(\theta-m)\le\chi^2_{d;\,\alpha}\bigr\},\tag{5.6}
$$

con $\chi^2_{d;\alpha}$ el cuantil que deja $\alpha$ a la derecha de la $\chi^2_d$. Para $d=2$ y 95 %, $\chi^2_{2;0{,}05}=5{,}991$.

**Demostración · [Proposición 5.12](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-elipse).** La densidad normal es una función decreciente de $Q(\theta)=(\theta-m)^\top\Sigma^{-1}(\theta-m)$, así que $\{\pi\ge k\}=\{Q\le c\}$ para algún $c$: las regiones HPD son elipsoides de este tipo. Falta la probabilidad. Sea $\Sigma=LL^\top$ (Cholesky) y $Z=L^{-1}(\theta-m)$. Entonces $Z\sim N_d(0,I)$ y $Q=Z^\top L^\top\Sigma^{-1}LZ=Z^\top Z=\sum_jZ_j^2\sim\chi^2_d$ ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)). Así, $P(Q\le\chi^2_{d;\alpha})=1-\alpha$. $\blacksquare$

∎

**Ejemplo 5.13** (los coeficientes de la regresión). El conjunto `regresion` tiene 30 baterías con su temperatura de uso, sus ciclos previos (en cientos) y su autonomía. Con previa plana para los coeficientes y $\pi(\sigma)\propto1/\sigma$, la posterior de los coeficientes es una $t$ multivariada centrada en los de mínimos cuadrados ([cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html)); para la temperatura y los ciclos, el centro es $(-0{,}0531;\ -0{,}1549)$ y la correlación posterior, $-0{,}21$. Los intervalos marginales del 95 % son $(-0{,}0738;\ -0{,}0324)$ y $(-0{,}2509;\ -0{,}0589)$. La región conjunta del 95 % es la elipse con $2F_{2,27;0{,}05}=6{,}71$ en lugar de 5,99, porque la $t$ tiene colas más gruesas que la normal; es la misma región de confianza de [Modelos lineales, cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html). Si se usara la normal, el rectángulo de los dos intervalos marginales tendría probabilidad conjunta 0,904, no 0,95; con correlación 0,9 sería 0,930, pero la elipse ocuparía apenas un poco más de la mitad del área del rectángulo. El punto verdadero de la simulación, $(-0{,}045;\ -0{,}18)$, cae dentro.

*Diagrama: **La elipse y el rectángulo.** La región creíble del 95 % para los coeficientes de temperatura y ciclos, con el rectángulo de los dos intervalos marginales encima. Las esquinas del rectángulo quedan fuera de la elipse; la elipse tiene zonas fuera del rectángulo. El punto verdadero cae dentro de las dos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-diagrama-9))

Si se necesitan intervalos para cada coordenada con una garantía conjunta, la salida simple es la de Bonferroni: intervalos marginales de nivel $1-\alpha/d$, cuyo rectángulo tiene al menos $1-\alpha$ (en el ejemplo, 97,5 % cada uno da 0,951 conjunto). Con muestras de Monte Carlo por cadenas de Markov (MCMC, *Markov chain Monte Carlo*), las regiones conjuntas se dibujan como contornos de densidad estimada (en ArviZ, con `az.plot_pair`) y, para muchas dimensiones, se reportan los intervalos marginales sabiendo lo que no dicen.

> **Laboratorio interactivo: Región creíble en dos dimensiones: mueve la correlación de una posterior bivariada y mira la elipse del 95 % frente al rectángulo de los dos intervalos marginales**
>
> Mueve la correlación de una posterior normal bivariada en unidades de desviación estándar. La gráfica dibuja 2000 muestras con semilla 2026, la elipse del 95 % y el rectángulo de los dos intervalos marginales del 95 % (o los de Bonferroni). La lectura da la probabilidad exacta del rectángulo, las fracciones de muestras dentro de cada región y sus áreas. Toca la gráfica para poner un punto de prueba: con $\rho=0{,}9$, una esquina como $(1{,}9;\ -1{,}9)$ está dentro del rectángulo y muy lejos de la elipse.
>
> Toca o haz clic en la gráfica para poner un punto de prueba: la lectura dice si es creíble según la elipse y según el rectángulo. Con ρ fuerte, las esquinas del rectángulo son valores casi imposibles que el rectángulo acepta.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#05-lab-5

> **En la práctica.** **Intervalos creíbles en los programas de hoy.** ArviZ calcula el HDI de las muestras (`az.hdi`) y el intervalo de colas iguales (`az.eti`); desde su versión 1, `az.summary` reporta por omisión el de colas iguales del 89 %. Stan y `cmdstanpy` dan cuantiles. Las plataformas de pruebas A/B bayesianas reportan, en lugar de un valor p, la probabilidad posterior de que la variante B supere a la A y un intervalo creíble de la diferencia. En confiabilidad, el «límite superior de confianza» de una tasa de falla con cero fallas observadas tiene su versión bayesiana: el cuantil 0,95 de la posterior gamma o beta, que con una previa de fábrica aprovecha la experiencia de otros lotes. La aproximación de Laplace vive en INLA (*integrated nested Laplace approximation*), el método de R-INLA para modelos latentes gaussianos, y en la aproximación de Laplace de `cmdstanpy` (`laplace_sample`); la escala logit para proporciones, en todos los modelos logísticos del [cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html).

## Ejercicios

**Ejercicio 5.1** ★☆☆. Con la posterior Beta(15, 385), ¿qué intervalo unilateral creíble del 99 % da una cota superior para la tasa de defectuosas? ¿Cómo se lo dirías a la jefatura?

**Pista.** Es el cuantil 0,99 de la posterior: `scipy.stats.beta(15, 385).ppf(0.99)`.

**Solución.** $q_{0{,}99}=0{,}0629$, así que $P(p\le0{,}0629\mid y)=0{,}99$. «Con lo que sabíamos y lo que vimos en los seis lotes, la tasa de defectuosas es menor que 6,3 % con probabilidad 99 %.»

**Ejercicio 5.2** ★☆☆. Para una posterior $\text{Beta}(1,b)$ con $b>1$, que sale con previa uniforme y ninguna defectuosa en $b-1$ celdas, demuestra que el HPD del 95 % es $[0,\ 1-0{,}05^{1/b}]$ y calcúlalo para 50 celdas.

**Pista.** La densidad $b(1-p)^{b-1}$ es decreciente: el HPD empieza en 0. La función de distribución es $1-(1-p)^b$.

**Solución.** Como la densidad decrece, $\{f\ge k\}=[0,c]$ y se pide $1-(1-c)^b=0{,}95$, es decir, $c=1-0{,}05^{1/b}$. Con 50 celdas y ninguna defectuosa, $b=51$ y $c=1-0{,}05^{1/51}=0{,}0570$. Es la versión bayesiana de la «regla de tres» de los ingenieros, $3/n=0{,}06$.

**Ejercicio 5.3** ★★☆. La posterior de las fallas es Gamma(132, 62). Calcula su moda, la desviación de Laplace $H^{-1/2}$ y el intervalo de Laplace del 95 %, y compáralo con el de colas iguales (1,7813; 2,5073).

**Pista.** $h(\lambda)=131\log\lambda-62\lambda$; $h''(\lambda)=-131/\lambda^2$.

**Solución.** La moda es $131/62=2{,}1129$ y $H=131/2{,}1129^2=29{,}34$, así que $H^{-1/2}=0{,}1846$. El intervalo es $2{,}1129\pm1{,}96\cdot0{,}1846=(1{,}751;\ 2{,}475)$: corrido a la izquierda del exacto, como en la beta, pero poco, porque con forma 132 la gamma es casi simétrica.

**Ejercicio 5.4** ★★☆. Demuestra que, para una posterior simétrica y unimodal, el intervalo de colas iguales y el HPD coinciden.

**Pista.** Usa el teorema del intervalo más corto y la simetría alrededor de la moda.

**Solución.** Si $f(m+t)=f(m-t)$, el intervalo de colas iguales es $[m-c,m+c]$ con el mismo $c$ a cada lado, por simetría de las colas. Sus extremos tienen la misma densidad, $f(m-c)=f(m+c)$, y por el [Teorema 5.5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-corto) el único intervalo con masa $1-\alpha$ y extremos de igual densidad es el HPD.

**Ejercicio 5.5** ★★☆. Con la previa de la fábrica y solo los cuatro primeros lotes, la posterior es Beta(10, 290). Calcula $P(p>0{,}03\mid y)$ y el intervalo de colas iguales, y compáralo con el Clopper-Pearson (0,0142; 0,0708) de Inferencia. ¿Por qué el creíble es más angosto?

**Pista**

`stats.beta(10, 290).sf(0.03)` y `.ppf([0.025, 0.975])`.

**Solución.** $P(p>0{,}03\mid y)=0{,}59$ y el intervalo es $(0{,}0162;\ 0{,}0564)$, de largo 0,040 frente a 0,057. Es más angosto porque la previa aporta el equivalente de 100 celdas más con una tasa de 3 %, y además tira de los extremos hacia 0,03; Clopper-Pearson, en cambio, es conservador por construcción.

**Ejercicio 5.6** ★★☆. Calcula la cobertura frecuentista exacta del intervalo creíble con previa uniforme cuando $n=2$ y $p=0{,}5$.

**Pista.** Hay tres resultados posibles, $x=0,1,2$, con posteriores Beta(1, 3), Beta(2, 2) y Beta(3, 1). Mira cuáles contienen a 0,5.

**Solución.** Beta(1, 3) tiene cuantil 0,975 igual a $1-0{,}025^{1/3}=0{,}708$, así que su intervalo $(0{,}0084;\ 0{,}708)$ contiene a 0,5; por simetría, también el de Beta(3, 1); y Beta(2, 2), simétrica en 0,5, también. La cobertura es $1$: con tan pocos datos, el creíble es tan ancho que cubre siempre en $p=0{,}5$.

**Ejercicio 5.7** ★★★. Demuestra que si $\theta\mid y\sim N_2(m,\Sigma)$ con correlación $\rho$, el rectángulo formado por los intervalos marginales $m_j\pm z\sigma_j$ tiene probabilidad $\int_{-z}^{z}\varphi(u)\bigl[\Phi\bigl(\tfrac{z-\rho u}{\sqrt{1-\rho^2}}\bigr)-\Phi\bigl(\tfrac{-z-\rho u}{\sqrt{1-\rho^2}}\bigr)\bigr]du$, y que con $\rho=0$ vale $(1-\alpha)^2$.

**Pista.** Estandariza y escribe $Z_2=\rho Z_1+\sqrt{1-\rho^2}\,W$ con $W$ independiente de $Z_1$.

**Solución.** Con $Z_j=(\theta_j-m_j)/\sigma_j$, el par $(Z_1,Z_2)$ es normal estándar con correlación $\rho$, y $Z_2=\rho Z_1+\sqrt{1-\rho^2}W$. Condicionando en $Z_1=u$, $P(|Z_2|\le z\mid u)=P\bigl(\tfrac{-z-\rho u}{\sqrt{1-\rho^2}}\le W\le\tfrac{z-\rho u}{\sqrt{1-\rho^2}}\bigr)$; integrando contra $\varphi(u)$ en $|u|\le z$ sale la fórmula. Con $\rho=0$ el corchete es $P(|W|\le z)=1-\alpha$ y la integral de $\varphi$ también, así que el producto es $(1-\alpha)^2=0{,}9025$ para 95 %.

**Ejercicio 5.8** ★★★. Demuestra que los extremos $\ell<u$ del HPD de una posterior $\text{Gamma}(a,b)$ con $a>1$ cumplen $(a-1)\log(u/\ell)=b\,(u-\ell)$, y verifica la igualdad con el HPD de la posterior de las fallas, $(1{,}7712;\ 2{,}4959)$.

**Pista.** Por el [Teorema 5.5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-corto), $f(\ell)=f(u)$ con $f(\lambda)\propto\lambda^{a-1}e^{-b\lambda}$. Toma logaritmos.

**Solución.** La gamma con $a>1$ es unimodal, así que el HPD cumple $\ell^{a-1}e^{-b\ell}=u^{a-1}e^{-bu}$; tomando logaritmos, $(a-1)(\log u-\log\ell)=b(u-\ell)$. Junto con $F(u)-F(\ell)=0{,}95$, son dos ecuaciones para dos incógnitas. Con $a=132$ y $b=62$: $131\log(2{,}4959/1{,}7712)=131\cdot0{,}3430=44{,}93$ y $62\cdot0{,}7247=44{,}93$.

## Con la IA

### Prompt para la IA: ¿Creíble o de confianza?

```
Te voy a pasar un informe con un intervalo del 95 % para una tasa (de defectos, de conversión, de abandono). Dime si es un intervalo creíble o de confianza por cómo está construido, reescribe la frase de conclusión para que diga exactamente lo que ese intervalo afirma, y dime qué previa haría falta para que el número fuera un intervalo creíble con previa no informativa.
```

### Prompt para la IA: Revisa mi demostración del intervalo más corto

```
Te voy a pasar mi demostración de que el HPD es el intervalo más corto para una posterior unimodal. Revisa la derivada de la longitud, el argumento de que el signo cambia una sola vez y por qué el intervalo encontrado es el conjunto de nivel de la densidad. Señala el primer paso que falla sin darme la demostración completa.
```

## La idea clave

Un intervalo creíble es un conjunto con probabilidad posterior $1-\alpha$, y por eso se lee como se quisiera leer uno de confianza: la tasa de defectuosas de la fábrica está entre 0,0212 y 0,0582 con probabilidad 0,95, dados la previa y los seis lotes. Entre todos los intervalos con esa probabilidad, el de colas iguales es invariante y fácil de explicar, y el HPD es el más corto, porque sus extremos tienen la misma densidad. Con previa no informativa, los creíbles son buenos intervalos de confianza; con previa informativa, ganan precisión donde la previa acierta y pierden cobertura donde no. La aproximación de Laplace pone una normal en la moda, buena en el centro y mala en las colas, y el teorema de Bernstein-von Mises dice que, en modelos regulares y con muchos datos, la posterior es esa normal y la previa se olvida. En varias dimensiones, la región es una elipse, no el rectángulo de los marginales. **Un intervalo creíble dice dónde está el parámetro con cierta probabilidad, dado lo observado.**

## Pruébate

### Pruébate

- **¿Qué tiene probabilidad 0,95 en un intervalo creíble y qué en uno de confianza?**
  Respuesta: En el creíble, el parámetro, con los datos fijos; en el de confianza, el procedimiento, con el parámetro fijo y la muestra al azar.
- **¿Qué propiedad tienen los dos extremos de un intervalo HPD de una posterior unimodal?**
  Respuesta: La misma densidad posterior.
- **¿Cuál de los dos intervalos, colas iguales o HPD, se conserva al cambiar de parámetro con una función creciente?**
  Respuesta: El de colas iguales, porque sus extremos son cuantiles.
- **¿Por qué la aproximación de Laplace de Beta(4, 58) pone masa en $p<0$?**
  Respuesta: Porque es una normal simétrica centrada en la moda 0,05 con desviación 0,028, y la beta está pegada a 0 con una cola derecha larga.
- **¿Qué hipótesis del teorema de Bernstein-von Mises falla si la tasa verdadera es exactamente 0?**
  Respuesta: Que el valor verdadero sea un punto interior del espacio de parámetros.
- **¿Qué probabilidad conjunta tiene el rectángulo de dos intervalos marginales del 95 % si los parámetros son independientes?**
  Respuesta: $0{,}95^2=0{,}9025$.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es una previa de concordancia (*probability matching prior*) y qué mostraron Welch y Peers en 1963 sobre la previa de Jeffreys y la cobertura de los intervalos unilaterales?
   Pista: busca «probability matching priors Welch Peers 1963».
2. ¿Qué es la distancia de variación total entre dos distribuciones y por qué es la que usa el teorema de Bernstein-von Mises?
   Pista: busca «total variation distance probability measures».
3. ¿Por qué Kruschke propone comparar el intervalo creíble con una región de equivalencia práctica (ROPE, *region of practical equivalence*) para decidir con intervalos creíbles?
   Pista: busca «Kruschke HDI region of practical equivalence».
4. ¿Qué son las bandas creíbles simultáneas para una curva, por ejemplo la media de una regresión en todas las temperaturas a la vez?
   Pista: busca «simultaneous credible bands Bayesian regression».
5. ¿Cómo funciona INLA y para qué modelos fue diseñada?
   Pista: busca «INLA Rue Martino Chopin 2009 latent Gaussian models».

## Para saber más

### Para saber más

- [Credible interval](https://en.wikipedia.org/wiki/Credible_interval) · intervalos creíbles, colas iguales y HPD, en inglés
- [Bernstein–von Mises theorem](https://en.wikipedia.org/wiki/Bernstein%E2%80%93von_Mises_theorem) · el enunciado y su historia, en inglés
- [Laplace's method](https://en.wikipedia.org/wiki/Laplace%27s_method) · el método de Laplace para integrales, en inglés
- [Interval estimation for a binomial proportion (Brown, Cai y DasGupta, 2001)](https://projecteuclid.org/journals/statistical-science/volume-16/issue-2/Interval-Estimation-for-a-Binomial-Proportion/10.1214/ss/1009213286.full) · la comparación de coberturas de Wald, Wilson, Clopper-Pearson y Jeffreys, en inglés
- [arviz.hdi](https://python.arviz.org/projects/stats/en/latest/api/generated/arviz_stats.hdi.html) · el intervalo de máxima densidad en ArviZ, en inglés
- [The Bernstein-von Mises theorem under misspecification (Kleijn y van der Vaart, 2012)](https://projecteuclid.org/journals/electronic-journal-of-statistics/volume-6/issue-none/The-Bernstein-Von-Mises-theorem-under-misspecification/10.1214/12-EJS675.full) · el teorema demostrado con detalle, incluso cuando el modelo está mal especificado, en inglés

---

# Contraste bayesiano y selección de modelos

*¿La tasa de defectuosas de la fábrica es la nominal de 3 %, o hay que dejarla libre? ¿Las fallas diarias son de Poisson, o hace falta una binomial negativa? Dos modelos para los mismos datos se comparan por lo bien que predijeron lo que pasó. Este capítulo define la verosimilitud marginal, demuestra que es el producto de las predicciones que el modelo hizo lote a lote, construye con ella el factor de Bayes y la navaja de Occam automática, muestra la paradoja de Lindley, deduce el BIC con la aproximación de Laplace y pasa a los criterios que miden la predicción de datos nuevos: DIC, WAIC y la validación cruzada dejando uno fuera. Cierra con las comprobaciones predictivas posteriores y con el promedio de modelos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí el modelo estaba dado y la pregunta era el parámetro. Ahora hay varios modelos para los mismos datos y la pregunta es cuál usar. Inferencia estadística respondió con el contraste de hipótesis y el valor p ([Inferencia, cap. 7](https://aaramirez.github.io/mate-inferencia/07-neyman-pearson.html)) y con la razón de verosimilitudes ([Inferencia, cap. 8](https://aaramirez.github.io/mate-inferencia/08-razon-de-verosimilitudes.html)). La respuesta bayesiana trata el modelo como un parámetro más, con su previa y su posterior, y mide cada modelo por lo bien que **predijo** los datos.

## La verosimilitud marginal: cuánto predijo el modelo antes de ver los datos

> **Imagínalo así.** Dos meteorólogos dan pronósticos todos los días. Uno es prudente: «mañana, entre 0 y 40 milímetros de lluvia». El otro se compromete: «entre 5 y 10». Al cabo de un mes, se suma cuánta probabilidad le dio cada uno a la lluvia que de hecho cayó. El prudente nunca falla del todo, pero reparte tanto que le toca poco a cada día; el comprometido gana si acierta y pierde mucho si no. La **verosimilitud marginal** es ese puntaje acumulado.

**Observación 6.1** (La fábrica y sus dos preguntas). Celdas Ejemplo encontró 2, 1, 3, 1, 2 y 3 defectuosas en seis lotes de 50: 12 de 300. El modelo $M_0$ dice que la tasa es la nominal, $p=0{,}03$. El modelo $M_1$ deja $p$ libre con una previa: la uniforme o la de la fábrica, $\text{Beta}(3,97)$. Las 60 fallas diarias de la línea suman 127, con media 2,1167 y varianza 2,5794; con previa $\text{Gamma}(5,2)$, la Poisson da la posterior $\text{Gamma}(132,62)$ ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). La varianza mayor que la media sugiere probar una binomial negativa. Los datos son ficticios y salen de `celdas.py` con semilla 2026.

**Definición 6.2** (verosimilitud marginal). Sea $M$ un modelo con verosimilitud $p(y\mid\theta,M)$ y previa propia $\pi(\theta\mid M)$. Su **verosimilitud marginal** o **evidencia** (*marginal likelihood*, *evidence*) es

$$
m(y\mid M)=\int_\Theta p(y\mid\theta,M)\,\pi(\theta\mid M)\,d\theta ,\tag{6.1}
$$

la densidad previa predictiva del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html) evaluada en los datos observados. Si $M$ no tiene parámetros libres, $m(y\mid M)=p(y\mid M)$.

Es el denominador de Bayes, el que se ignoraba porque no depende de $\theta$. Ahora es el protagonista: no depende de $\theta$, pero sí del modelo. Para $M_0$, con $p=0{,}03$ fija, es la probabilidad binomial de los seis lotes. Para $M_1$ con previa $\text{Beta}(a,b)$, es la beta-binomial:

$$
m(y\mid M_1)=\prod_{j=1}^{6}\binom{50}{y_j}\cdot\frac{B(a+12,\ b+288)}{B(a,b)} .
$$

**Teorema 6.3** (la evidencia es el producto de las predictivas secuenciales). Si las observaciones $y_1,\dots,y_n$ son condicionalmente independientes dado $\theta$, entonces

$$
m(y_{1:n})=\prod_{i=1}^{n}p(y_i\mid y_{1:i-1}),\qquad p(y_i\mid y_{1:i-1})=\int p(y_i\mid\theta)\,\pi(\theta\mid y_{1:i-1})\,d\theta ,\tag{6.2}
$$

donde $\pi(\theta\mid y_{1:0})=\pi(\theta)$. En particular, $\log m(y)$ es la suma de los logaritmos de las probabilidades que el modelo le dio a cada dato antes de verlo, con lo aprendido de los anteriores.

**Demostración · [Teorema 6.3](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-secuencial).** La densidad conjunta de los datos bajo el modelo es $m(y_{1:n})$. Por la regla de la cadena, $m(y_{1:n})=\prod_i m(y_i\mid y_{1:i-1})$, con $m(y_i\mid y_{1:i-1})=m(y_{1:i})/m(y_{1:i-1})$. Falta ver que este cociente es la predictiva. Con la independencia condicional, $m(y_{1:i})=\int p(y_i\mid\theta)\,p(y_{1:i-1}\mid\theta)\,\pi(\theta)\,d\theta$. Dividiendo por $m(y_{1:i-1})$ y usando Bayes, $p(y_{1:i-1}\mid\theta)\pi(\theta)/m(y_{1:i-1})=\pi(\theta\mid y_{1:i-1})$, así que

$$
\frac{m(y_{1:i})}{m(y_{1:i-1})}=\int p(y_i\mid\theta)\,\pi(\theta\mid y_{1:i-1})\,d\theta=p(y_i\mid y_{1:i-1}).
$$

Multiplicando de $i=1$ a $n$, el producto es telescópico y da $m(y_{1:n})/m(y_{1:0})=m(y_{1:n})$, porque $m(y_{1:0})=1$. $\square$

∎

El teorema dice qué mide la evidencia: el desempeño del modelo como **pronosticador**, dato a dato, sin mirar el dato antes de pronosticarlo. Y el orden no importa: el producto es el mismo en cualquier orden, porque el lado izquierdo es simétrico.

*Diagrama: **La evidencia como producto de predictivas.** Para cada lote, la probabilidad que cada modelo le dio al resultado antes de verlo. La previa uniforme le dio solo 0,020 al primer lote; después aprende, pero ya pagó.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-1))

Con los seis lotes, $\log m=-9{,}04$ para $p=0{,}03$, $-9{,}50$ para la previa $\text{Beta}(3,97)$ y $-12{,}13$ para la uniforme. La uniforme empezó diciendo que cualquier tasa entre 0 y 1 era igual de posible, así que le dio a «2 defectuosas en 50» una probabilidad de $1/51=0{,}0196$; la de la fábrica le dio 0,2016. Esa primera predicción explica casi toda la diferencia.

## El factor de Bayes y las probabilidades posteriores de los modelos

**Definición 6.4** (factor de Bayes). El **factor de Bayes** (*Bayes factor*) de $M_0$ frente a $M_1$ es el cociente de sus evidencias,

$$
B_{01}(y)=\frac{m(y\mid M_0)}{m(y\mid M_1)},\qquad B_{10}=1/B_{01}.\tag{6.3}
$$

Con probabilidades previas $P(M_0)$ y $P(M_1)$ para los modelos, Bayes aplicado al índice del modelo da

$$
\frac{P(M_0\mid y)}{P(M_1\mid y)}=B_{01}(y)\cdot\frac{P(M_0)}{P(M_1)} .\tag{6.4}
$$

Es la forma de Bayes con apuestas: **apuesta posterior = factor de Bayes × apuesta previa**. El factor es la parte que ponen los datos; la apuesta previa, la que pone quien decide. Con dos modelos y previa ½ a cada uno, $P(M_0\mid y)=B_{01}/(1+B_{01})$.

**Ejemplo 6.5** (¿la tasa es la nominal?). Con 12 de 300 y la uniforme como previa de $M_1$, $B_{01}=e^{-9{,}039+12{,}130}=22{,}0$: los datos favorecen 22 a 1 a la tasa nominal, y con apuestas previas parejas $P(M_0\mid y)=0{,}957$. Con la previa de la fábrica, $B_{01}=1{,}59$ y $P(M_0\mid y)=0{,}614$: los dos modelos predijeron casi lo mismo, porque la previa ya estaba concentrada cerca de 3 %. Con Jeffreys, $B_{01}=13{,}65$. El valor p bilateral de la prueba binomial de $p=0{,}03$ es 0,306: tampoco rechaza.

*Diagrama: **Lo que predecía cada modelo para el total.** Las tres previas predictivas de las defectuosas en 300. En el 12 observado, las alturas son 0,0731, 0,0460 y 0,0033; sus cocientes son los factores 1,59 y 22,0.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-2))

El factor de Bayes no es un valor p. El valor p mide qué tan raro es el dato bajo $H_0$, sin mirar ninguna alternativa; el factor compara dos predicciones. Y su escala se lee directamente. Kass y Raftery (1995) propusieron una tabla para $B$ a favor de un modelo: de 1 a 3, apenas mencionable; de 3 a 20, positiva; de 20 a 150, fuerte; más de 150, muy fuerte.

*Diagrama: **La escala de Kass y Raftery.** Los factores del capítulo sobre la escala logarítmica: 22,0 es evidencia fuerte; 1,59 y 2,48, apenas mencionables.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-4))

> **Laboratorio interactivo: Dos modelos para la misma muestra: mueve los datos y mira cómo cambia el factor de Bayes y la probabilidad de cada modelo**
>
> Mueve las defectuosas $y$, el número de celdas $n$, la tasa $p_0$ de $M_0$ y la probabilidad previa de $M_0$. La primera gráfica muestra las dos previas predictivas de $y$; el factor de Bayes es el cociente de sus alturas en el dato. La segunda dibuja $\log_{10}B_{01}$ para todos los $y$ posibles, con las líneas de la escala de Kass y Raftery, y la barra de las probabilidades posteriores de los modelos. Prueba 18 en 300 con previa uniforme: el valor p es 0,006 y $B_{01}=0{,}78$, apenas a favor de $M_1$.
>
> Abajo: log₁₀ B₀₁ para cada y posible (arriba de 0 gana M₀), con líneas punteadas en B = 3, 20 y 150 hacia cada lado, y la barra de P(M₀ | y) y P(M₁ | y).
>
> El factor de Bayes es el cociente de las dos alturas en el dato observado: cuánto mejor lo predijo M₀ que M₁ antes de verlo. Mueve y y mira cuándo gana cada modelo; luego cambia la previa de M₁.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-1

Tres advertencias. Primera: la previa de $\theta$ dentro de cada modelo **importa**, y no se olvida con muchos datos como pasaba con la posterior ([cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html)): cambiarla de la uniforme a la de la fábrica bajó el factor de 22,0 a 1,59. Segunda: por la misma razón, **no se puede usar una previa impropia** para un parámetro que está en un modelo y no en el otro. Si $\pi(\theta)=c$ con $c$ arbitraria, $m(y\mid M_1)$ queda multiplicada por $c$ y el factor también. Tercera: cuando los dos modelos comparten un parámetro con el mismo papel, como la $\lambda$ de las fallas, la constante aparece arriba y abajo y sí se cancela.

## La navaja de Occam automática: por qué el factor de Bayes castiga la complejidad

Un modelo con más parámetros ajusta mejor: la verosimilitud máxima de $M_1$ en $\hat p=0{,}04$ es $e^{-8{,}571}$, más alta que la de $M_0$ en $0{,}03$, $e^{-9{,}039}$. La razón de verosimilitudes favorece a $M_1$ por 1,60, y ningún modelo con $p$ libre puede quedar por debajo de uno con $p$ fija. Sin embargo, la evidencia de $M_1$ con la uniforme es mucho menor. La razón es que $m(y)$ **es una distribución sobre los datos**: suma 1 entre todos los resultados posibles.

*Diagrama: **Occam como reparto.** El modelo simple predice pocos conjuntos de datos y les da mucha probabilidad; el flexible predice muchos y le toca poca a cada uno. Donde caen los datos que el simple explica, gana el simple.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-3))

La aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html) lo dice con una fórmula. Aplicada a la integral [(6.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-marginal) en una dimensión,

$$
m(y)\approx \underbrace{p(y\mid\hat\theta)}_{\text{mejor ajuste}}\times\underbrace{\pi(\hat\theta)\sqrt{2\pi}\,\sigma_{\text{post}}}_{\text{factor de Occam}},\tag{6.5}
$$

con $\sigma_{\text{post}}$ la desviación de la normal de Laplace. El **factor de Occam** es, más o menos, el ancho de la posterior dividido por el ancho de la previa: la fracción del espacio de parámetros que sobrevive a los datos. Con la uniforme, $\pi(\hat p)=1$ y $\sigma_{\text{post}}=0{,}0113$: el factor vale $0{,}0284$, $\log=-3{,}56$. Entonces $\log m\approx-8{,}571-3{,}563=-12{,}134$, frente al exacto $-12{,}130$. $M_1$ ajusta mejor por $e^{0{,}47}$ y paga $e^{-3{,}56}$ por haber reservado probabilidad para tasas que los datos descartaron.

> **Laboratorio interactivo: Navaja de Occam: compara un modelo rígido y uno flexible y mira cómo cada uno reparte su probabilidad entre todos los conjuntos de datos posibles**
>
> Para un lote de 50, la probabilidad que le da cada modelo a cada número de defectuosas: el rígido con $p=0{,}03$ y el flexible con $p\sim\text{Beta}$, de centro y peso ajustables. El sombreado marca dónde gana el rígido y la lectura cuenta cuántos resultados necesita cada uno para juntar el 95 %. Con «M₁ uniforme», el flexible le da $1/51$ a cada resultado; con «M₁ = previa de la fábrica», casi coincide con el rígido. Mueve el dato observado hasta donde la flexibilidad paga.
>
> Cada modelo reparte una probabilidad total de 1 entre los 51 resultados posibles. Baja el peso de la previa: M₁ se vuelve flexible, cubre más resultados y le da menos a cada uno. Súbelo: M₁ se parece cada vez más a M₀.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-4

## La paradoja de Lindley y la sensibilidad a previas difusas

La sensibilidad a la previa tiene un caso extremo. Un auditor de calidad prueba 20 000 celdas y encuentra 655 defectuosas: $\hat p=0{,}0328$, con $z=2{,}28$ y valor p bilateral 0,024 contra $p=0{,}03$. La prueba clásica rechaza al 5 %. Con la uniforme como previa de $M_1$, $B_{01}=25{,}4$: evidencia fuerte **a favor** de la tasa nominal. Con 100 000 celdas y 3110 defectuosas, el valor p es 0,042 y $B_{01}=93{,}1$. Es la **paradoja de Lindley** (Lindley, 1957), y la normal permite verla entera.

**Proposición 6.6** (factor de Bayes para la media normal). Sean $y_1,\dots,y_n$ independientes $N(\theta,\sigma^2)$ con $\sigma$ conocida. Se compara $H_0:\theta=0$ con $H_1:\theta\sim N(0,\tau^2)$. Con $z=\sqrt n\,\bar y/\sigma$ y $r=n\tau^2/\sigma^2$,

$$
B_{01}=\sqrt{1+r}\;\exp\Bigl(-\frac{z^2}{2}\,\frac{r}{1+r}\Bigr).\tag{6.6}
$$

Para $z$ fijo, $B_{01}\to\infty$ cuando $r\to\infty$, ya sea porque crece $\tau$ o porque crece $n$. Si $|z|>1$, el mínimo sobre $r$ se alcanza en $r=z^2-1$ y vale $|z|\,e^{-(z^2-1)/2}$.

**Demostración · [Proposición 6.6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-lindley).** La media $\bar y$ es suficiente y la parte de la verosimilitud que no depende de $\theta$ es la misma en los dos modelos, así que se cancela y basta comparar las densidades de $\bar y$. Bajo $H_0$, $\bar y\sim N(0,\sigma^2/n)$. Bajo $H_1$, $\bar y=\theta+(\bar y-\theta)$ es la suma de dos normales independientes, $N(0,\tau^2)$ y $N(0,\sigma^2/n)$, así que $\bar y\sim N(0,\tau^2+\sigma^2/n)$. Con $v_0=\sigma^2/n$ y $v_1=\tau^2+\sigma^2/n=v_0(1+r)$,

$$
B_{01}=\frac{(2\pi v_0)^{-1/2}e^{-\bar y^2/(2v_0)}}{(2\pi v_1)^{-1/2}e^{-\bar y^2/(2v_1)}}=\sqrt{\frac{v_1}{v_0}}\exp\Bigl(-\frac{\bar y^2}{2v_0}\Bigl(1-\frac{v_0}{v_1}\Bigr)\Bigr)=\sqrt{1+r}\,\exp\Bigl(-\frac{z^2}{2}\frac{r}{1+r}\Bigr),
$$

porque $\bar y^2/v_0=z^2$ y $1-1/(1+r)=r/(1+r)$. Cuando $r\to\infty$, el exponente tiende a $-z^2/2$, que es finito, y $\sqrt{1+r}\to\infty$. Para el mínimo, $g(r)=\log B_{01}=\tfrac12\log(1+r)-\tfrac{z^2}{2}\tfrac{r}{1+r}$ tiene $g'(r)=\tfrac{1}{2(1+r)}-\tfrac{z^2}{2(1+r)^2}=\tfrac{(1+r)-z^2}{2(1+r)^2}$, que es negativa para $1+r<z^2$ y positiva después. El mínimo está en $1+r=z^2$, donde $B_{01}=|z|\,e^{-(z^2-1)/2}$. $\square$

∎

Con $z=1{,}96$, justo en el borde del 5 %, la previa normal **más favorable** a la alternativa da $B_{01}=0{,}473$: apuestas de 2,1 a 1 contra $H_0$, evidencia apenas mencionable. Con $z=2{,}2$, el mínimo es 0,323. Un valor p de 0,05 es mucha menos evidencia de lo que su nombre sugiere; esta es una de las razones del debate de 2019 sobre «abandonar la significancia estadística».

*Diagrama: **La paradoja de Lindley.** Con $z=2{,}2$ fijo, el factor $B_{01}$ según qué tan difusa es la previa de la alternativa: baja hasta 0,323 en $nτ^2/σ^2=3{,}84$ y después crece sin límite, aunque el valor p siga siendo 0,028.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-5))

La lectura no es que una de las dos respuestas esté mal: contestan preguntas distintas. Con $n$ grande y $z$ fijo, $\bar y=z\sigma/\sqrt n$ es diminuto. El valor p dice que $\theta=0$ exactamente es poco creíble; el factor dice que, entre «exactamente 0» y «cualquier cosa del orden de $\tau$», el dato está mucho más cerca de lo primero. Si la pregunta práctica es si la tasa se alejó **en algo que importe**, ninguna de las dos la contesta: hace falta definir qué diferencia importa, como en el criterio de Kruschke que compara el intervalo creíble con una región de equivalencia práctica (ROPE, *region of practical equivalence*).

> **Laboratorio interactivo: La paradoja de Lindley: ensancha la previa de la alternativa y mira cómo el factor de Bayes favorece a la nula aunque el valor p sea pequeño**
>
> Fija el estadístico $z$ y mueve el ancho $\tau/\sigma$ de la previa de $H_1$ y el tamaño de muestra $n$. La gráfica de arriba es $B_{01}$ en escala logarítmica según $\tau$; la de abajo, la previa de $\theta$ y la verosimilitud de la media. Pulsa «Ensanchar la previa ×10» varias veces: el valor p no cambia, y el factor pasa de favorecer a $H_1$ a favorecer a $H_0$. «La previa más favorable a H₁» lleva al mínimo de [(6.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-lindley).
>
> El valor p solo depende de z, no de τ. El factor de Bayes sí: una previa muy ancha reparte la probabilidad de H₁ en valores de θ enormes que los datos descartan, y H₁ predice mal. Pulsa «Ensanchar» varias veces.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-2

## BIC como aproximación del factor de Bayes (deducción)

Schwarz (1978) buscó una aproximación de $\log m(y)$ que no necesitara la previa: el **criterio de información bayesiano** (BIC, *Bayesian information criterion*). Sale de Laplace.

**Teorema 6.7** (el BIC aproxima la evidencia). Sea un modelo regular con $d$ parámetros, $n$ observaciones independientes e idénticamente distribuidas, estimador de máxima verosimilitud $\hat\theta$ interior y previa continua y positiva en $\hat\theta$. Entonces

$$
\log m(y)=\log p(y\mid\hat\theta)-\frac d2\log n+O_p(1),\tag{6.7}
$$

y el **criterio de información bayesiano** $\text{BIC}=-2\log p(y\mid\hat\theta)+d\log n$ cumple $\text{BIC}=-2\log m(y)+O_p(1)$. Así, $\tfrac12(\text{BIC}_1-\text{BIC}_0)$ aproxima $\log B_{01}$.

**Demostración · [Teorema 6.7](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-bic).** Sea $h(\theta)=\log p(y\mid\theta)+\log\pi(\theta)$, con máximo en $\tilde\theta$, y $H=-\nabla^2h(\tilde\theta)$. La aproximación de Laplace ([Proposición 5.8](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html#bay05-laplace)) aplicada a $m(y)=\int e^{h(\theta)}d\theta$ da

$$
\log m(y)=\log p(y\mid\tilde\theta)+\log\pi(\tilde\theta)+\frac d2\log(2\pi)-\frac12\log\det H+o_p(1).
$$

Se reemplaza cada término. Como $\log\pi$ no crece con $n$ y $\log p(y\mid\theta)$ es una suma de $n$ términos, $\tilde\theta-\hat\theta=O_p(1/n)$; y como el gradiente de $\log p(y\mid\cdot)$ se anula en $\hat\theta$, el desarrollo de Taylor da $\log p(y\mid\tilde\theta)=\log p(y\mid\hat\theta)+O_p(1/n)$. Por la ley de los grandes números, $H=n\,\bar I+O_p(\sqrt n)$, con $\bar I$ la información de Fisher de una observación en $\hat\theta$, que es definida positiva; entonces $\log\det H=d\log n+\log\det\bar I+o_p(1)$. Los términos $\log\pi(\tilde\theta)$, $\tfrac d2\log 2\pi$ y $\log\det\bar I$ son $O_p(1)$. Juntando, $\log m(y)=\log p(y\mid\hat\theta)-\tfrac d2\log n+O_p(1)$, y al multiplicar por $-2$ sale el BIC. $\square$

∎

El término $\tfrac d2\log n$ es el factor de Occam: cada parámetro libre cuesta $\tfrac12\log n$ en la escala logarítmica. El precio de la deducción es el $O_p(1)$, que contiene la previa y no se anula. Para los lotes, el BIC de $M_1$ supera al de $M_0$ por $-0{,}94+\log300=4{,}77$, así que $B_{01}\approx e^{2{,}38}=10{,}9$: está entre el 22,0 de la uniforme y el 1,59 de la previa de la fábrica, y no es ninguno de los dos. El BIC corresponde a una previa con la información de una sola observación (la previa de información unitaria de Kass y Wasserman); sirve para ordenar modelos con muchos datos y no para dar un número fino.

## Criterios predictivos: DIC, WAIC y validación cruzada dejando uno fuera (LOO)

La evidencia mide cómo predijo el modelo **antes** de ver los datos, con la previa. Otra pregunta, a menudo más útil, es cómo predecirá datos **nuevos** con la posterior. Si $p_t$ es la distribución verdadera de un dato nuevo $\tilde y_i$, la cantidad que se quiere es la **densidad predictiva logarítmica esperada** (*expected log predictive density*)

$$
\text{elpd}=\sum_{i=1}^{n}\int p_t(\tilde y_i)\,\log p(\tilde y_i\mid y)\,d\tilde y_i .\tag{6.8}
$$

Maximizar elpd es lo mismo que minimizar la divergencia de Kullback-Leibler de la predictiva a la verdad, porque difieren en un término que no depende del modelo ([Teoría de la información, cap. 3](https://aaramirez.github.io/teoria-de-la-informacion/03-informacion-mutua-y-divergencia.html)). No se conoce $p_t$, así que hay que estimarla con los mismos datos. Con muestras $\theta^{(1)},\dots,\theta^{(S)}$ de la posterior, el ajuste dentro de la muestra es

$$
\text{lppd}=\sum_{i=1}^{n}\log\Bigl(\frac1S\sum_{s=1}^{S}p(y_i\mid\theta^{(s)})\Bigr),
$$

que es optimista: el modelo ya vio $y_i$. Los criterios le restan una penalización.

**Definición 6.8** (criterios de la desviación y ampliamente aplicable). El **criterio de información de la desviación** (DIC, *deviance information criterion*; Spiegelhalter y otros, 2002) es $\text{DIC}=-2\log p(y\mid\bar\theta)+2p_D$, con $\bar\theta$ la media posterior y $p_D=2\bigl(\log p(y\mid\bar\theta)-E_{\theta\mid y}\log p(y\mid\theta)\bigr)$. El **criterio de información ampliamente aplicable** (WAIC, *widely applicable information criterion*; Watanabe, 2010) es

$$
\text{WAIC}=-2\,(\text{lppd}-p_{\text{waic}}),\qquad p_{\text{waic}}=\sum_{i=1}^{n}\operatorname{Var}_{\theta\mid y}\bigl(\log p(y_i\mid\theta)\bigr).\tag{6.9}
$$

Los dos están en la escala de la desviación, $-2\times$ log densidad: menor es mejor. $p_D$ y $p_{\text{waic}}$ son **números efectivos de parámetros**.

DIC usa un solo punto, la media posterior, y falla cuando esa media no representa a la posterior (posteriores asimétricas o multimodales, parámetros discretos). WAIC usa la posterior completa y funciona punto por punto. Watanabe demostró que WAIC es asintóticamente equivalente a la validación cruzada dejando uno fuera, incluso en modelos **singulares** como las mezclas y las redes neuronales, donde la información de Fisher no es invertible y el BIC no vale. Aquí se enuncia sin demostración.

La tercera vía estima elpd directamente con la **validación cruzada dejando uno fuera** (LOO, *leave-one-out*): predecir cada dato con el modelo ajustado **sin** ese dato, $\text{elpd}_{\text{loo}}=\sum_i\log p(y_i\mid y_{-i})$, como en [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/04-validacion.html) con $K=n$. Reajustar $n$ veces es caro, pero no hace falta.

**Proposición 6.9** (LOO con una sola posterior). Si las observaciones son condicionalmente independientes dado $\theta$, $\pi(\theta\mid y_{-i})\propto\pi(\theta\mid y)/p(y_i\mid\theta)$ y

$$
p(y_i\mid y_{-i})=\frac{1}{E_{\theta\mid y}\bigl[1/p(y_i\mid\theta)\bigr]} .\tag{6.10}
$$

**Demostración · [Proposición 6.9](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-loo).** Por la independencia condicional, $\pi(\theta\mid y)\propto p(y_i\mid\theta)\,p(y_{-i}\mid\theta)\,\pi(\theta)\propto p(y_i\mid\theta)\,\pi(\theta\mid y_{-i})$, de donde $\pi(\theta\mid y_{-i})=c\,\pi(\theta\mid y)/p(y_i\mid\theta)$ con $c^{-1}=\int\pi(\theta\mid y)/p(y_i\mid\theta)\,d\theta=E_{\theta\mid y}[1/p(y_i\mid\theta)]$. Entonces $p(y_i\mid y_{-i})=\int p(y_i\mid\theta)\,\pi(\theta\mid y_{-i})\,d\theta=c\int\pi(\theta\mid y)\,d\theta=c$. $\square$

∎

Con muestras, [(6.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-loo) es un muestreo de importancia con pesos $r_s=1/p(y_i\mid\theta^{(s)})$, el tema del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html). Si $y_i$ es un dato influyente, unos pocos pesos son enormes y su varianza puede ser infinita. Vehtari, Gelman y Gabry (2017) proponen el **muestreo de importancia suavizado con Pareto** (PSIS, *Pareto smoothed importance sampling*): ajustar una distribución de Pareto generalizada a los pesos más grandes y reemplazarlos por sus cuantiles. El parámetro de forma estimado, $\hat k$, es un diagnóstico: con $\hat k<0{,}5$ los pesos tienen varianza finita; hasta 0,7 la estimación sigue siendo útil; por encima de 0,7, no es confiable y hay que reajustar sin ese dato. Sus propiedades se enuncian aquí con esa referencia.

*Diagrama: **La escalera de los criterios.** Arriba, la evidencia y el BIC, que miden cuánto predijo el modelo antes; abajo, DIC, WAIC y LOO, que estiman cuánto predecirá después. A la derecha, los valores para las fallas con Poisson y con binomial negativa, todos en la escala de $-2\times\log$: menor es mejor.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-6))

**Ejemplo 6.10** (Poisson o binomial negativa para las fallas). La binomial negativa da a cada día media $\lambda$ y varianza $\lambda+\kappa\lambda^2$, con la misma previa $\text{Gamma}(5,2)$ para $\lambda$ y $\kappa\sim\text{Exp}(1)$ para la sobredispersión; con $\kappa=0$ es la Poisson. Las evidencias son $-109{,}87$ y $-110{,}77$: $B=2{,}48$ a favor de la Poisson, y $P(\text{Poisson}\mid y)=0{,}712$. La posterior de $\kappa$ tiene mediana 0,134 e intervalo (0,0075; 0,404): poca sobredispersión, compatible con que no haya ninguna. Los criterios predictivos casi empatan: WAIC 218,49 y 218,58, DIC 218,26 y 218,66, $\text{elpd}_{\text{loo}}$ $-109{,}25$ (error estándar 6,04) y $-109{,}29$ (5,08), todos con $\hat k<0{,}7$. La diferencia es mucho menor que su error estándar: con 60 días, los dos modelos predicen igual de bien. El BIC, 220,39 contra 223,47, sugiere $B\approx4{,}7$, otra vez lejos del exacto.

El factor de Bayes depende de la previa de $\kappa$; los criterios predictivos, casi nada. Si la previa se pone en cambio sobre $\phi=1/\kappa$, con $\phi\sim\text{Gamma}(2;\,0{,}1)$ (forma y tasa, media 20), el factor pasa a 0,67 y la balanza se inclina hacia la binomial negativa. Es Lindley otra vez: la evidencia castiga los valores de $\kappa$ que la previa consideraba y los datos descartan.

> **Laboratorio interactivo: LOO paso a paso: quita una observación a la vez y mira la densidad predictiva de cada punto y su k de Pareto señalar los influyentes**
>
> La regresión de la autonomía de 30 baterías sobre la temperatura, con previa plana. Toca un punto o pulsa «Quitar la siguiente»: la recta discontinua es la ajustada sin esa batería. Abajo, para cada batería, $\log p(y_i\mid y_{-i})$ exacto (30 reajustes) y por PSIS con 2000 muestras de una sola posterior, y el $\hat k$ de cada una. Con «La batería 16, tres horas arriba», ese punto se vuelve atípico, su $\hat k$ pasa de 0,7 y PSIS deja de coincidir con el exacto. Mueve su autonomía con el deslizador para ver dónde cruza el umbral.
>
> LOO pregunta qué tan bien se predice cada batería con un modelo que no la vio. Reajustar 30 veces es caro; PSIS lo estima con las mismas muestras de la posterior, repesadas. El k de Pareto avisa cuándo ese atajo falla: por encima de 0,7, hay que reajustar sin el punto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-5

*Diagrama: **El k de Pareto señala al influyente.** En verde, el $\hat k$ de las 30 baterías con los datos originales, todos bajo 0,7; en anaranjado, con la batería 16 tres horas arriba: su $\hat k$ sube a 1,38 y elpd_loo cae de −25,90 a −46,78.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-9))

### Práctica (en la terminal): WAIC y LOO para dos regresiones con PyMC y ArviZ

Vas a ajustar dos regresiones de la autonomía de las 30 baterías, una solo con la temperatura y otra con la temperatura y los ciclos, y a compararlas con WAIC y LOO. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `waic_loo.py` en la carpeta.

```
"""WAIC y LOO para dos regresiones de la autonomía ajustadas con PyMC.

Uso: python waic_loo.py   (en la carpeta estadistica-bayesiana, con el entorno activado)
"""
import numpy as np
import matplotlib.pyplot as plt
import pymc as pm
import arviz as az
from celdas import cargar

d = cargar("regresion")
y = d.horas.to_numpy(copy=True)
# y[15] += 3                                 # prueba: vuelve atípica la batería 16 y mira su k
temp = d.temperatura.to_numpy() - 25          # centradas: el intercepto es la autonomía a 25 °C
cic = d.ciclos.to_numpy() - 4                 # y a 400 ciclos

def ajustar(con_ciclos):
    with pm.Model():
        b0 = pm.Normal("b0", 12, 5)
        bt = pm.Normal("bt", 0, 1)
        mu = b0 + bt * temp
        if con_ciclos:
            bc = pm.Normal("bc", 0, 1)
            mu = mu + bc * cic
        sigma = pm.HalfNormal("sigma", 1)
        pm.Normal("y", mu, sigma, observed=y)
        return pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026,
                         idata_kwargs={"log_likelihood": True}, progressbar=False)

def waic(idata):
    """WAIC a mano: lppd menos la varianza de la log-verosimilitud de cada punto."""
    ll = idata.log_likelihood["y"].values.reshape(-1, len(y))     # (muestras, observaciones)
    lppd = np.log(np.exp(ll).mean(axis=0)).sum()
    p_waic = ll.var(axis=0, ddof=1).sum()
    return lppd - p_waic, p_waic

modelos = {"solo temperatura": ajustar(False), "temperatura y ciclos": ajustar(True)}
for nombre, idata in modelos.items():
    print(f"\n== {nombre}")
    print(az.summary(idata, kind="stats", ci_prob=0.95, round_to=3))
    elpd_w, p_w = waic(idata)
    loo = az.loo(idata)
    print(f"WAIC: elpd {elpd_w:.2f}, p_waic {p_w:.2f}  |  LOO: elpd {loo.elpd:.2f} "
          f"(ee {loo.se:.2f}), p_loo {loo.p:.2f}")
    k = loo.pareto_k.values
    peores = np.argsort(k)[::-1][:3]
    print("k de Pareto más altos:", ", ".join(f"batería {i + 1}: {k[i]:.2f}" for i in peores))

print()
comp = az.compare(modelos, round_to=2)
print(comp[["rank", "elpd", "p", "elpd_diff", "dse", "weight"]])

fig, ejes = plt.subplots(1, 2, figsize=(10, 3.5), sharey=True)
for ax, (nombre, idata) in zip(ejes, modelos.items()):
    k = az.loo(idata).pareto_k.values
    ax.plot(np.arange(1, 31), k, "o")
    ax.axhline(0.7, color="C3", ls="--")
    ax.set_title(nombre)
    ax.set_xlabel("batería")
ejes[0].set_ylabel("k de Pareto")
plt.tight_layout()
plt.savefig("waic_loo.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python waic_loo.py
```

3. Quita el `#` de la línea `# y[15] += 3` y vuelve a ejecutarlo.

**Qué observar:** los dos criterios ordenan igual. Solo con la temperatura, WAIC da elpd $-25{,}83$ con $p_{\text{waic}}=2{,}84$ y LOO $-25{,}90$ (error estándar 4,02) con $p_{\text{loo}}=2{,}91$; con temperatura y ciclos, $-22{,}03$ y $-22{,}15$ (4,08), con unos 4 parámetros efectivos. `az.compare` pone primero al de dos variables, con una diferencia de $-3{,}75$ y error estándar de la diferencia 2,29, y le da peso 1. Todas las $\hat k$ son menores que 0,5; las más altas son 0,45 (batería 16) y 0,48 (batería 9). Con la batería 16 tres horas arriba, su $\hat k$ sube a 1,61 en el primer modelo, el error estándar de LOO pasa a 15 y WAIC y LOO dejan de coincidir ($-45{,}96$ y $-47{,}34$): ArviZ avisa que hay $\hat k$ altas. Las versiones 1 de ArviZ ya no traen `az.waic`, por eso WAIC se calcula a mano en `waic()`. En Windows, si no hay un compilador de C, PyTensor avisa y muestrea más lento: unos 5 segundos por modelo.

## Comprobaciones predictivas posteriores: simular datos del modelo y compararlos con los reales

Todos los criterios anteriores comparan modelos entre sí; ninguno dice si el mejor es **bueno**. Para eso, se le pide al modelo que genere datos y se mira si se parecen a los reales. Es la idea de Rubin (1984) y de Gelman, Meng y Stern (1996).

**Definición 6.11** (comprobación predictiva posterior). Sea $T(y)$ un estadístico elegido para mirar un aspecto de los datos. Las **réplicas** $y^{\text{rep}}$ se simulan de la predictiva posterior, $p(y^{\text{rep}}\mid y)=\int p(y^{\text{rep}}\mid\theta)\,\pi(\theta\mid y)\,d\theta$: se toma $\theta^{(s)}$ de la posterior y un conjunto de datos completo con ese $\theta^{(s)}$. El **valor p predictivo posterior** es

$$
p_B=P\bigl(T(y^{\text{rep}})\ge T(y)\mid y\bigr).\tag{6.11}
$$

Un $p_B$ cercano a 0 o a 1 dice que, en el aspecto que mide $T$, los datos son raros para el modelo.

*Diagrama: **La Poisson frente a sus réplicas.** A la izquierda, cuántos días tuvieron 0 a 8 fallas, con el 90 % de esas cuentas en 4000 réplicas; a la derecha, el cociente varianza/media de las réplicas y el observado, 1,219, con $p_B=0{,}117$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-8))

Con la Poisson y las 60 fallas, $T=\text{varianza}/\text{media}$ da 1,219 en los datos y $p_B=0{,}117$ en la figura: una de cada nueve réplicas es tan sobredispersa como los datos. Los días sin fallas, 8 observados contra 7,3 en promedio, dan $p_B=0{,}44$; el máximo de 7, $p_B=0{,}32$. La Poisson pasa las tres comprobaciones, lo mismo que dijeron el factor de Bayes y LOO.

Dos cuidados. El estadístico se elige según lo que importa para la decisión: si la planta dimensiona repuestos por el peor día, el máximo; si planifica personal, los días sin fallas. Y como los datos se usan dos veces, para ajustar y para comparar, $p_B$ tiende a quedarse lejos de 0 y 1 más que un valor p clásico: es una herramienta para encontrar fallas, no un contraste con nivel 5 %. La versión con la previa, la comprobación predictiva previa, revisa la previa antes de ver los datos ([cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html)).

> **Laboratorio interactivo: Comprobación predictiva: compara histogramas de datos simulados por el modelo con los observados**
>
> Cada réplica es un mes de 60 días simulado con un $\lambda$ de la posterior y 60 conteos de Poisson. Arriba, las cuentas de los datos en barras y las de veinte réplicas en puntos; abajo, el histograma del estadístico en mil réplicas con la línea del observado y el valor $p_B$. Cambia el estadístico y pide otra tanda. Luego elige «un mes con rachas»: datos sobredispersos simulados con semilla 2026, que la Poisson no reproduce.
>
> Cada réplica es un mes de 60 días simulado así: un λ de la posterior Gamma(5 + Σy, 2 + 60) y luego 60 conteos de Poisson con ese λ. Si los datos reales se ven raros entre las réplicas, el modelo no los explica.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-lab-3

## Promediar modelos en lugar de elegir uno

Elegir un modelo y olvidar los otros esconde una incertidumbre: la de cuál modelo es. Si interesa una cantidad $\Delta$, como las fallas de mañana, el **promedio bayesiano de modelos** (*Bayesian model averaging*) la predice con todos:

$$
p(\Delta\mid y)=\sum_{k}P(M_k\mid y)\,p(\Delta\mid y,M_k) .\tag{6.12}
$$

Es la regla de la probabilidad total aplicada al índice del modelo, nada más.

*Diagrama: **El promedio de los dos modelos de fallas.** La predictiva de la Poisson, la de la binomial negativa y su mezcla con pesos 0,712 y 0,288.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-10))

Para las fallas, la Poisson da $P(\text{6 o más fallas mañana})=0{,}023$, la binomial negativa 0,043 y el promedio 0,028. Si un día de 6 fallas obliga a detener la línea, el promedio es la cifra honesta: incluye la posibilidad de que haya sobredispersión. Los pesos heredan la sensibilidad del factor de Bayes a la previa de $\kappa$. Por eso Yao, Vehtari, Simpson y Gelman (2018) proponen el **apilamiento** (*stacking*): pesos que maximizan la predicción LOO de la mezcla. Son los que reporta la columna `weight` de `az.compare`; en la práctica, 1 y 0 para las dos regresiones.

*Diagrama: **El flujo de trabajo bayesiano.** Modelo, previa, comprobación predictiva previa, ajuste, diagnóstico, comprobación predictiva posterior, comparación de modelos y decisión o promedio, con las flechas de regreso cuando algo falla.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#06-diagrama-7))

> **En la práctica.** **Comparar modelos en los programas de hoy.** ArviZ trae `az.loo`, `az.compare` (con pesos por apilamiento) y `az.plot_ppc`; en R, el paquete `loo` hace lo mismo para Stan y `brms`, y `bridgesampling` calcula verosimilitudes marginales con muestras. PyMC y Stan generan réplicas con `pm.sample_posterior_predictive` y el bloque `generated quantities`. Las plataformas de pruebas A/B que reportan «probabilidad de que B sea mejor» resuelven un problema de estimación, no de selección; las que reportan un factor de Bayes heredan su sensibilidad a la previa. En mantenimiento predictivo, elegir entre Poisson y binomial negativa para las fallas cambia el inventario de repuestos, y ahí se usa el promedio. El BIC sigue en todos los programas de regresión: `statsmodels` lo reporta junto al criterio de Akaike.

## Ejercicios

**Ejercicio 6.1** ★☆☆. Con $B_{01}=22{,}0$ a favor de la tasa nominal, ¿cuál es $P(M_0\mid y)$ si la jefatura le daba a priori solo 0,2 de probabilidad a que la tasa fuera la nominal?

**Pista.** Usa [(6.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#eq:bay06-odds) con apuesta previa $0{,}2/0{,}8$.

**Solución.** La apuesta posterior es $22{,}0\cdot0{,}25=5{,}5$, así que $P(M_0\mid y)=5{,}5/6{,}5=0{,}846$. Con la previa de la fábrica, $B_{01}=1{,}59$ da apuesta $0{,}40$ y $P(M_0\mid y)=0{,}284$.

**Ejercicio 6.2** ★☆☆. Comprueba con la previa uniforme que la probabilidad previa predictiva de «2 defectuosas en 50» es $1/51$, y explica por qué es la misma para cualquier número de defectuosas.

**Pista.** $\int_0^1\binom{50}{k}p^k(1-p)^{50-k}\,dp=\binom{50}{k}B(k+1,51-k)$.

**Solución.** $\binom{50}{k}\frac{k!\,(50-k)!}{51!}=\frac{50!}{k!(50-k)!}\cdot\frac{k!(50-k)!}{51\cdot50!}=\frac1{51}$. No depende de $k$: la previa uniforme de $p$ da una predictiva uniforme sobre los 51 resultados posibles. Por eso, frente a $p=0{,}03$, que le da 0,2555 a $k=2$, la uniforme pierde ese lote por un factor de 13.

**Ejercicio 6.3** ★★☆. Con $z=1{,}96$ y la normal de [Proposición 6.6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html#bay06-lindley), ¿para qué valores de $r=n\tau^2/\sigma^2$ el factor $B_{01}$ es mayor que 1, es decir, favorece a la nula aunque el valor p sea 0,05?

**Pista.** Resuelve $\tfrac12\log(1+r)=\tfrac{z^2}{2}\,\tfrac{r}{1+r}$ numéricamente; la función $g(r)$ de la demostración es negativa entre 0 y una raíz $r^*$.

**Solución.** $g(0)=0$, $g$ baja hasta su mínimo en $r=z^2-1=2{,}84$ y luego crece. La raíz positiva de $(1+r)\log(1+r)=3{,}8416\,r$ es $r^*=41{,}6$: para $r>41{,}6$, es decir, una previa con desviación más de $\sqrt{41{,}6}\approx6{,}4$ veces el error estándar de $\bar y$, el factor favorece a $H_0$.

**Ejercicio 6.4** ★★☆. Sea $M_0:p=p_0$ un caso particular de $M_1:p\sim\pi_1$. Demuestra la **razón de Savage-Dickey**, $B_{01}=\pi_1(p_0\mid y)/\pi_1(p_0)$: el factor de Bayes es cuánto subió (o bajó) la densidad de $p_0$ al ver los datos. Úsala para recalcular el 1,59 y el 22,0 de la fábrica.

**Pista.** Escribe Bayes para $M_1$ evaluado en $p=p_0$ y despeja $m_1$.

**Solución.** $M_0$ no tiene parámetros libres, así que $m_0=p(y\mid p_0)$. En $M_1$, Bayes en el punto $p_0$ dice $\pi_1(p_0\mid y)=p(y\mid p_0)\,\pi_1(p_0)/m_1$, de donde $m_1=p(y\mid p_0)\,\pi_1(p_0)/\pi_1(p_0\mid y)$ y $B_{01}=m_0/m_1=\pi_1(p_0\mid y)/\pi_1(p_0)$. Con Beta(3, 97), la posterior Beta(15, 385) vale 36,19 en 0,03 y la previa, 22,75: el cociente es 1,59. Con la uniforme, la previa vale 1 y la posterior Beta(13, 289) vale 22,0 en 0,03: ese es el factor.

**Ejercicio 6.5** ★★☆. Para las fallas, la log-verosimilitud máxima de la Poisson es $-108{,}150$ y la de la binomial negativa, con dos parámetros, $-107{,}642$. Calcula los BIC y los criterios de información de Akaike (AIC, *Akaike information criterion*), y di qué ordenan.

**Pista.** $\text{AIC}=-2\log L+2d$, $\text{BIC}=-2\log L+d\log60$, con $\log60=4{,}094$.

**Solución.** Poisson: BIC $216{,}30+4{,}09=220{,}39$, AIC $218{,}30$. Binomial negativa: BIC $215{,}28+8{,}19=223{,}47$, AIC $219{,}28$. Los dos prefieren la Poisson; el BIC con más fuerza, porque cobra $\log60\approx4{,}1$ por parámetro y el AIC, 2. El AIC apunta a la predicción, como WAIC y LOO, que casi empataron.

**Ejercicio 6.6** ★★☆. Explica por qué $p_{\text{waic}}$ de la Poisson para las fallas, 1,18, se parece al número de parámetros, y por qué el de la binomial negativa, 1,43, no llega a 2.

**Pista.** Piensa en cuánto se mueve la log-verosimilitud de cada punto al recorrer la posterior, y en qué tan concentrada está la posterior de $\kappa$ cerca de 0.

**Solución.** En modelos regulares con muchos datos, $p_{\text{waic}}$ se acerca a la dimensión, y la Poisson tiene uno. En la binomial negativa, la previa y los datos empujan a $\kappa$ hacia valores chicos (mediana 0,134), donde el modelo se parece a la Poisson y la log-verosimilitud cambia poco con $\kappa$: el segundo parámetro está «medio usado».

**Ejercicio 6.7** ★★★. Demuestra que en el modelo normal con varianza conocida y previa plana sobre la media, $p_D$ del DIC es exactamente 1.

**Pista.** La posterior es $N(\bar y,\sigma^2/n)$ y $\log p(y\mid\theta)=c-\tfrac{1}{2\sigma^2}\sum(y_i-\theta)^2$.

**Solución.** $\sum(y_i-\theta)^2=\sum(y_i-\bar y)^2+n(\bar y-\theta)^2$, así que $\log p(y\mid\theta)=c'-\tfrac{n}{2\sigma^2}(\theta-\bar y)^2$. Con $\bar\theta=\bar y$, $\log p(y\mid\bar\theta)=c'$, y $E\log p(y\mid\theta)=c'-\tfrac{n}{2\sigma^2}\cdot\tfrac{\sigma^2}{n}=c'-\tfrac12$. Entonces $p_D=2\cdot\tfrac12=1$.

**Ejercicio 6.8** ★★★. Con la previa de la fábrica, ¿cuántas defectuosas en 300 harían falta para que $B_{01}$ bajara de $1/20$, evidencia fuerte contra la tasa nominal? Compáralo con el valor p binomial en ese punto.

**Pista.** Usa el laboratorio 1 o calcula $\log B_{01}(y)=\log\text{Bin}(y;300,0{,}03)-\log\text{BetaBin}(y;300,3,97)$ para $y=18,19,\dots$

**Solución.** Con 19 defectuosas, $B_{01}=0{,}086$; con 20, $0{,}045$, ya por debajo de $1/20$. En $y=20$ el valor p bilateral es 0,00097: para que el factor de Bayes hable fuerte contra la nula, hace falta un valor p de una milésima, no de 0,05. Con 17 defectuosas el valor p ya es 0,016 y el factor, 0,26, apenas positivo para $M_1$.

## Con la IA

### Prompt para la IA: ¿Qué pregunta contesta mi criterio?

```
Te voy a pasar dos modelos que ajusté a los mismos datos y los números que obtuve (factor de Bayes, BIC, WAIC, LOO con sus errores estándar y los k de Pareto). Dime qué pregunta contesta cada número, si alguno es sensible a la previa y cómo, si la diferencia de LOO es grande frente a su error estándar y qué comprobación predictiva posterior me recomiendas para ver si el mejor modelo es además bueno.
```

### Prompt para la IA: Revisa mi deducción del BIC

```
Te voy a pasar mi deducción del BIC a partir de la aproximación de Laplace de la verosimilitud marginal. Revisa que el orden de cada término esté justificado (la distancia entre la moda y el estimador de máxima verosimilitud, el determinante del hessiano, el término de la previa) y señala el primer paso donde algo falla, sin darme la deducción completa.
```

## La idea clave

La verosimilitud marginal de un modelo es la probabilidad que le dio a los datos antes de verlos, y se descompone en las predicciones que hizo dato a dato. El factor de Bayes compara dos de esas predicciones y, por la apuesta previa, da la probabilidad posterior de cada modelo. Castiga solo la complejidad, porque un modelo flexible reparte su probabilidad entre más resultados, pero depende de la previa de los parámetros extra, y con previas difusas lleva a la paradoja de Lindley. El BIC lo aproxima sin previa, con error de orden 1. DIC, WAIC y LOO estiman otra cosa: cómo predecirá el modelo datos nuevos; LOO con PSIS señala con su $\hat k$ los datos influyentes. Las comprobaciones predictivas posteriores dicen si el modelo elegido reproduce los datos, y el promedio de modelos evita apostar todo a uno. **Un modelo bueno es uno que predice bien datos que no ha visto, y la verosimilitud marginal mide exactamente eso.**

## Pruébate

### Pruébate

- **¿Qué mide la verosimilitud marginal de un modelo?**
  Respuesta: La probabilidad que el modelo, con su previa, le daba a los datos observados antes de verlos; equivale al producto de sus predicciones dato a dato.
- **¿Qué parte de la apuesta posterior entre dos modelos ponen los datos?**
  Respuesta: El factor de Bayes; la apuesta previa la pone quien decide.
- **¿Por qué no se puede usar una previa impropia para un parámetro que solo está en uno de los modelos?**
  Respuesta: Porque la constante arbitraria de la previa multiplica la evidencia de ese modelo y el factor de Bayes queda indeterminado.
- **¿Qué le pasa al factor de Bayes de la media normal si la previa de la alternativa se hace muy ancha con el valor p fijo?**
  Respuesta: Crece sin límite a favor de la nula: la paradoja de Lindley.
- **¿Cuánto cuesta cada parámetro libre en el BIC?**
  Respuesta: $\log n$ en la escala de $-2\log$, es decir, $\tfrac12\log n$ en la de la log-evidencia.
- **¿Qué indica un $\hat k$ de Pareto mayor que 0,7 en LOO?**
  Respuesta: Que la estimación por PSIS de la predictiva de ese dato no es confiable; el dato es influyente y conviene reajustar sin él.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la razón de densidades de Savage-Dickey y en qué condiciones da el factor de Bayes para modelos anidados?
   Pista: busca «Savage-Dickey density ratio Bayes factor nested models».
2. ¿Qué son los factores de Bayes intrínsecos y fraccionales, y qué problema de las previas impropias intentan resolver?
   Pista: busca «intrinsic Bayes factor Berger Pericchi 1996» y «fractional Bayes factor O'Hagan».
3. ¿Qué propusieron Benjamin y otros 72 autores en 2017 al pedir bajar el umbral de significancia a 0,005, y qué tiene que ver con el mínimo del factor de Bayes?
   Pista: busca «redefine statistical significance 0.005 Bayes factor bound».
4. ¿Cómo se calcula una verosimilitud marginal a partir de muestras de Monte Carlo por cadenas de Markov (MCMC, *Markov chain Monte Carlo*) con el muestreo puente (*bridge sampling*)?
   Pista: busca «bridge sampling marginal likelihood Meng Wong».
5. ¿Qué es la validación cruzada dejando un grupo fuera (*leave-future-out*, *leave-one-group-out*) y cuándo es la correcta en series de tiempo o en modelos jerárquicos?
   Pista: busca «leave-future-out cross-validation Bürkner Gabry Vehtari».

## Para saber más

### Para saber más

- [Bayes factor](https://en.wikipedia.org/wiki/Bayes_factor) · el factor de Bayes y la escala de Kass y Raftery, en inglés
- [Lindley's paradox](https://en.wikipedia.org/wiki/Lindley%27s_paradox) · la paradoja con un ejemplo numérico, en inglés
- [Bayesian information criterion](https://en.wikipedia.org/wiki/Bayesian_information_criterion) · el BIC y su relación con el factor de Bayes, en inglés
- [Practical Bayesian model evaluation using leave-one-out cross-validation and WAIC (Vehtari, Gelman y Gabry, 2017)](https://arxiv.org/abs/1507.04544) · el artículo de LOO con PSIS y el diagnóstico k, en inglés
- [Cross-validation FAQ (Vehtari)](https://users.aalto.fi/~ave/CV-FAQ.html) · preguntas frecuentes sobre LOO, sus errores estándar y los k altos, en inglés
- [Bayesian workflow (Gelman y otros, 2020)](https://arxiv.org/abs/2011.01808) · el flujo de trabajo bayesiano completo, con las comprobaciones predictivas, en inglés

---

# Computación bayesiana: Monte Carlo, muestreo de importancia y MCMC en la práctica

*La posterior de los seis lotes tiene fórmula, Beta(15, 385), y por eso sirve de banco de pruebas: cualquier método que la calcule de otra manera tiene que dar media 0,0375 y P(p > 0,03 | y) = 0,7775. Este capítulo la recalcula sin la fórmula: con muestras directas, con pesos de importancia, con cadenas de Metropolis y de Gibbs, con el Monte Carlo hamiltoniano que usan Stan y PyMC y con una aproximación variacional. Y aprende a desconfiar: una muestra de importancia que se ve bien y no lo está, cuatro cadenas que no se juntan, un R-hat de 1,69 y una normal que se queda corta en las colas.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí, cada posterior tuvo nombre: la beta, la gamma o la $t$ del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html). Sin conjugación, queda previa por verosimilitud dividida por una integral que no se sabe hacer. Este capítulo trata de cómo vivir sin esa integral. Los algoritmos de cadenas de Markov, Metropolis-Hastings y el muestreador de Gibbs, se construyen y se demuestran en [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html) (caps. 10 y 11 de su temario); aquí se aplican a posteriores y, sobre todo, se diagnostican.

## La integral que no se puede hacer: la constante de normalización

> **Imagínalo así.** Para saber qué piensa un país no se entrevista a todos: se entrevista a mil escogidos al azar y se cuentan las respuestas, sabiendo cuánto puede equivocarse la cuenta. Con la posterior pasa lo mismo: si no se puede integrar, se le sacan muestras y toda pregunta se contesta contando.

**Observación 7.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio del curso, sigue probando sus celdas lote a lote; los datos son ficticios y salen de `celdas.py` con semilla 2026 ([cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html)). Los **seis lotes** (12 defectuosas en 300) con la previa Beta(3, 97), de posterior exacta Beta(15, 385), son el banco de pruebas. Se usan además la **autonomía** de 20 baterías para el muestreador de Gibbs y dos plantas de la red, la 3 (0 de 3) y la 6 (0 de 8), para la inferencia variacional.

La posterior es

$$
\pi(\theta\mid y)=\frac{p(y\mid\theta)\,\pi(\theta)}{m(y)},\qquad m(y)=\int p(y\mid\theta)\,\pi(\theta)\,d\theta,\tag{7.1}
$$

y lo que se le pregunta también es una integral.

**Definición 7.2** (posterior no normalizada y esperanza posterior). La **posterior no normalizada** es $\tilde\pi(\theta)=p(y\mid\theta)\,\pi(\theta)$, que se evalúa en cualquier $\theta$ sin conocer $m(y)$. Para una función $h$, la **esperanza posterior** es

$$
E[h(\theta)\mid y]=\frac{\int h(\theta)\,\tilde\pi(\theta)\,d\theta}{\int\tilde\pi(\theta)\,d\theta}.\tag{7.2}
$$

Con $h(\theta)=\theta$ es la media; con $h=\mathbf 1\{\theta\in C\}$, la probabilidad de $C$; con $h(\theta)=p(\tilde y\mid\theta)$, la predictiva posterior.

Con los lotes la integral sale cerrada: $m(y)=\prod_j\binom{50}{y_j}\,B(15,385)/B(3,97)$, y su logaritmo es $-9{,}5031$. Pero basta cambiar la previa por una normal sobre el logit de $p$, o pasar a las veinte plantas del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), con veintidós parámetros, para que no haya fórmula.

La primera salida es una **malla**: evaluar $\tilde\pi$ en puntos equiespaciados y aproximar las integrales de [(7.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-esperanza) por sumas, como en el [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html). Pero con 100 puntos por eje, diez parámetros piden $10^{20}$ evaluaciones. Por eso la computación bayesiana moderna es computación con muestras.

*Diagrama: **Tres maneras de conocer la posterior.** A la izquierda, la fórmula: la conjugada da Beta(15, 385) sin error, pero solo existe con conjugación. En el centro, la malla: previa por verosimilitud en cada punto, dividida por la suma; sirve en una o dos dimensiones. A la derecha, las muestras: mil valores de $p$ cuyo histograma sigue a la curva exacta, con un error que no depende de cuántos parámetros tenga el modelo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-1))

## Monte Carlo directo y su error

Si se pueden sacar valores $\theta^{(1)},\dots,\theta^{(S)}$ independientes de la posterior, cualquier esperanza se estima con un promedio.

**Definición 7.3** (estimador de Monte Carlo). El **estimador de Monte Carlo** (*Monte Carlo estimator*) de $\mu_h=E[h(\theta)\mid y]$ es

$$
\hat\mu_S=\frac1S\sum_{s=1}^Sh(\theta^{(s)}),\qquad \theta^{(s)}\overset{\text{iid}}{\sim}\pi(\theta\mid y).\tag{7.3}
$$

**Teorema 7.4** (el error de Monte Carlo). Si $\sigma_h^2=\operatorname{Var}[h(\theta)\mid y]<\infty$, entonces $E(\hat\mu_S)=\mu_h$, $\operatorname{Var}(\hat\mu_S)=\sigma_h^2/S$, $\hat\mu_S\to\mu_h$ casi seguramente y $\sqrt S(\hat\mu_S-\mu_h)\to N(0,\sigma_h^2)$ en distribución. El **error estándar de Monte Carlo** (*Monte Carlo standard error*, MCSE) es $\sigma_h/\sqrt S$, y se estima con la desviación de la muestra.

**Demostración · [Teorema 7.4](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-error-mc).** Las $h(\theta^{(s)})$ son independientes, cada una con media $\mu_h$ y varianza $\sigma_h^2$. La esperanza de su promedio es $\frac1S\sum_s\mu_h=\mu_h$. Por independencia, la varianza de la suma es la suma de las varianzas: $\operatorname{Var}(\sum_sh(\theta^{(s)}))=S\sigma_h^2$, y al dividir la suma por $S$ la varianza se divide por $S^2$: queda $\sigma_h^2/S$. La convergencia casi segura es la ley fuerte de los grandes números ([Probabilidades avanzadas, cap. 7](https://aaramirez.github.io/mate-probabilidades-avanzadas/07-leyes-de-los-grandes-numeros.html)) y la normal límite, el teorema central del límite ([cap. 8](https://aaramirez.github.io/mate-probabilidades-avanzadas/08-teorema-central-del-limite.html)), los dos para variables iid con varianza finita. $\blacksquare$

∎

La mala noticia: cada cifra decimal más cuesta cien veces más muestras. La buena: $\sigma_h/\sqrt S$ no menciona la dimensión de $\theta$.

**Ejemplo 7.5** (la posterior de los lotes, contada). Con `rng = np.random.default_rng(2026)` y `rng.beta(15, 385, S)`:

| $S$ | media | MCSE | $P(p>0{,}03\mid y)$ | MCSE |
|---|---|---|---|---|
| 100 | 0,03620 | 0,00090 | 0,7400 | 0,0439 |
| 1000 | 0,03718 | 0,00029 | 0,7610 | 0,0135 |
| 10 000 | 0,03742 | 0,00009 | 0,7762 | 0,0042 |
| exacto | 0,03750 |  | 0,7775 |  |

Para estimar la probabilidad con error estándar 0,001 hacen falta $S=0{,}7775\cdot0{,}2225/0{,}001^2\approx172\,994$ muestras.

Sacar muestras independientes es fácil con la transformada inversa o el rechazo de [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html). En dimensión alta no, y hacen falta las dos ideas que siguen: pesar las muestras o encadenarlas.

> **Laboratorio interactivo: Monte Carlo directo: aumenta el número de muestras con varias semillas y mira el error de la estimación caer como 1/√n**
>
> El laboratorio saca hasta 10 000 valores de Beta(15, 385) con 20 semillas a la vez. Elige qué se estima (la media, $P(p>0{,}03\mid y)$ o el cuantil 0,975) y mueve $S$. La gráfica de arriba, en escala logarítmica, pone el error de cada semilla en cada $S$, su raíz cuadrática media y la recta $\sigma/\sqrt S$, de pendiente $-1/2$; la de abajo, el histograma de la primera semilla sobre la curva exacta. La lectura compara el error medido con el teórico. ¿Cuál de las tres cantidades es la más cara de estimar, y por qué la del cuantil depende de la altura de la densidad?
>
> Cada semilla saca hasta 10 000 valores de Beta(15, 385) como cociente de gammas. Para el cuantil, el σ teórico es √(0,975 · 0,025) / π(ξ | y), con ξ el cuantil exacto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-4

## Muestreo de importancia: elegir la propuesta y vigilar los pesos

> **Imagínalo así.** Una encuestadora con oficina en la capital entrevista de más a los capitalinos, y después **pesa** cada respuesta: la de un capitalino cuenta menos, la del campo cuenta más. Funciona mientras haya algo de campo en la muestra; si nunca salió de la capital, ningún peso arregla lo que no se preguntó.

**Definición 7.6** (muestreo de importancia). Sea $q$ una densidad de la que se sabe sacar muestras, la **propuesta** (*proposal*), con $q(\theta)>0$ donde $\tilde\pi(\theta)>0$. El **muestreo de importancia** (*importance sampling*, IS) saca $\theta^{(s)}\sim q$ iid, les da **pesos** $w_s=\tilde\pi(\theta^{(s)})/q(\theta^{(s)})$ y estima

$$
\hat\mu_{\text{IS}}=\frac{\sum_sw_s\,h(\theta^{(s)})}{\sum_sw_s}.\tag{7.4}
$$

Como $m(y)$ aparece arriba y abajo, se cancela: [(7.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-is) es **autonormalizado**.

**Proposición 7.7** (por qué funciona el muestreo de importancia). (a) Si se conoce la posterior normalizada y $w=\pi(\theta\mid y)/q(\theta)$, el estimador $\frac1S\sum_sw_sh(\theta^{(s)})$ es insesgado para $\mu_h$, y $E_q(w)=1$. (b) Con $w=\tilde\pi/q$, $\frac1S\sum_sw_s$ es insesgado para $m(y)$, y el estimador autonormalizado [(7.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-is) converge casi seguramente a $\mu_h$.

**Demostración · [Proposición 7.7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-is-insesgado).** (a) Cada sumando tiene esperanza $E_q[wh]=\int\frac{\pi(\theta\mid y)}{q(\theta)}h(\theta)\,q(\theta)\,d\theta=\int h(\theta)\pi(\theta\mid y)\,d\theta=\mu_h$; la hipótesis $q>0$ donde $\tilde\pi>0$ garantiza que no se pierde ningún pedazo de la integral. Con $h\equiv1$, $E_q(w)=1$. (b) Igual, $E_q[\tilde\pi/q]=\int\tilde\pi=m(y)$. El numerador de [(7.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-is) dividido por $S$ converge casi seguramente a $\int h\tilde\pi=m(y)\mu_h$ y el denominador dividido por $S$, a $m(y)$, por la ley fuerte; el cociente converge a $\mu_h$. El cociente de dos estimadores insesgados no es insesgado: el autonormalizado tiene un sesgo de orden $1/S$. $\blacksquare$

∎

**Proposición 7.8** (tamaño efectivo de muestra del muestreo de importancia). Con pesos normalizados $w=\pi(\theta\mid y)/q(\theta)$, si $w$ y $(h-\mu_h)^2$ no están correlacionadas bajo la posterior, a primer orden

$$
\operatorname{Var}(\hat\mu_{\text{IS}})\approx\frac{\sigma_h^2}{S/E_q(w^2)},\qquad\text{es decir,}\qquad \text{ESS}=\frac{S}{E_q(w^2)}=\frac{S}{1+\operatorname{Var}_q(w)}\le S,\tag{7.5}
$$

el **tamaño efectivo de muestra** (*effective sample size*, ESS), que se estima con los pesos de la muestra como $\widehat{\text{ESS}}=(\sum_sw_s)^2/\sum_sw_s^2$, que tampoco depende de $m(y)$.

**Demostración · [Proposición 7.8](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-ess-is).** Escribe $\bar w=\frac1S\sum w_s$ y $\hat\mu_{\text{IS}}-\mu_h=\frac{\frac1S\sum_sw_s(h_s-\mu_h)}{\bar w}$, con $h_s=h(\theta^{(s)})$. El numerador tiene media $E_q[w(h-\mu_h)]=\int(h-\mu_h)\pi(\theta\mid y)\,d\theta=0$, y $\bar w\to E_q(w)=1$. A primer orden (el método delta), $\hat\mu_{\text{IS}}-\mu_h\approx\frac1S\sum_sw_s(h_s-\mu_h)$, un promedio de $S$ términos iid de media cero, de varianza $\frac1SE_q[w^2(h-\mu_h)^2]$. Como $q\,w=\pi(\cdot\mid y)$, esa esperanza es $E_\pi[w\,(h-\mu_h)^2]$, y sin correlación entre $w$ y $(h-\mu_h)^2$ bajo la posterior vale $E_\pi(w)\,\sigma_h^2$, con $E_\pi(w)=\int\frac{\pi^2}q=E_q(w^2)$. Queda $\sigma_h^2E_q(w^2)/S$, la varianza de un promedio de $S/E_q(w^2)$ muestras directas (Kong, 1992). Como $E_q(w)=1$, $E_q(w^2)=1+\operatorname{Var}_q(w)\ge1$. Para el estimador, $E_q(w^2)/E_q(w)^2$ se aproxima por $\frac1S\sum w_s^2/\bar w^2$, y $S$ dividido por eso es $(\sum w_s)^2/\sum w_s^2$; una constante que multiplique a todos los pesos se cancela. $\blacksquare$

∎

La trampa: $\widehat{\text{ESS}}$ usa los pesos que salieron, y los que rompen el estimador son los que casi nunca salen.

**Ejemplo 7.9** (cinco propuestas para la posterior de los lotes). Con 10 000 muestras y semilla 2026, el ESS de la muestra contra el teórico $S/E_q(w^2)$, calculado en una malla fina:

| propuesta $q$ | ESS en la muestra | ESS teórico | media pesada |
|---|---|---|---|
| la previa Beta(3, 97) | 53,7 % | 53,7 % | 0,03747 |
| $N(0{,}0375;\,0{,}02^2)$ | 61,1 % | 61,8 % | 0,03775 |
| $t_3(0{,}0375;\,0{,}0095)$ | 90,1 % | 89,9 % | 0,03748 |
| $N(0{,}0375;\,0{,}0095^2)$ | 96,4 % | ≈ 0 | 0,03745 |
| $N(0{,}0375;\,0{,}005^2)$ | 20,1 % | ≈ 0 | 0,03669 |

Con la previa como propuesta, cada muestra pesa su verosimilitud, $\tilde\pi/\pi=p(y\mid\theta)$. La normal con la desviación de la posterior parece casi perfecta, 96 %, y está rota: la cola derecha de la beta es mucho más gruesa que la de una normal, $\pi^2/q$ crece sin freno y $\log E_q(w^2)$ ronda 2500. Otra corrida puede traer una muestra de la cola que se lleve todo el peso. La $t_3$ con la misma escala cubre las colas y gana.

Regla práctica: **la propuesta debe tener colas más gruesas que la posterior**. Para vigilarlo, Vehtari y coautores ajustan una Pareto a los pesos más grandes; si su índice $\hat k$ pasa de 0,7, el estimador no es confiable. Ese **muestreo de importancia suavizado con Pareto** (*Pareto smoothed importance sampling*, PSIS) es el de la validación cruzada que deja uno fuera (*leave-one-out*, LOO) del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

*Diagrama: **Dos propuestas, dos destinos.** Arriba, la posterior Beta(15, 385) y la propuesta; abajo, el logaritmo del peso. A la izquierda, la previa Beta(3, 97), más ancha que la posterior: el log-peso es la log-verosimilitud, acotado, y el ESS de la muestra coincide con el teórico. A la derecha, una normal angosta: el log-peso crece como una parábola en las dos colas y el ESS teórico es prácticamente cero, aunque la muestra diga 20 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-2))

> **Laboratorio interactivo: Muestreo de importancia: mueve la propuesta sobre la posterior y mira cómo el tamaño efectivo de muestra cae cuando las colas no la cubren**
>
> El laboratorio saca 5000 muestras de la propuesta y dibuja la posterior Beta(15, 385), la propuesta, el histograma pesado y, abajo, el peso de cada muestra. Elige la familia (normal, $t$ con 3 grados de libertad o la previa de la fábrica) y mueve su centro y su escala. La lectura da el ESS de la muestra, el teórico y la media pesada contra la exacta 0,0375. Pon la normal con escala 0,0095 y después la $t$ con la misma escala: ¿por qué el ESS de la muestra casi no cambia y el teórico pasa de cero a 90 %? Busca con «Otra semilla» una corrida en que la normal angosta reciba una muestra de la cola.
>
> Cada muestra de q pesa w = π(p | y) / q(p). Con 5000 muestras, ESS = (Σw)² / Σw². El ESS teórico es 1 / E_q[(π/q)²], calculado en una malla fina: dice cuánto valdría la muestra si se repitiera muchas veces.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-1

## MCMC aplicado a la posterior (Metropolis-Hastings y Gibbs se construyen en Simulación)

Cuando ninguna propuesta fija cubre la posterior, cada muestra se propone cerca de la anterior: es una **cadena de Markov Monte Carlo** (*Markov chain Monte Carlo*, MCMC), cuya distribución estacionaria es la posterior. Su construcción y su teorema de convergencia están en [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html), y las cadenas de Markov, en [Procesos estocásticos](https://aaramirez.github.io/mate-procesos-estocasticos/temario.html).

**Observación 7.10** (lo que se usa de Simulación). Si la cadena es irreducible, aperiódica y tiene a $\pi(\theta\mid y)$ como estacionaria, $\frac1S\sum_sh(\theta^{(s)})\to E[h(\theta)\mid y]$ casi seguramente desde cualquier punto de partida (teorema ergódico). Metropolis-Hastings acepta la propuesta $\theta'$ con probabilidad $\min\{1,\tilde\pi(\theta')q(\theta\mid\theta')/[\tilde\pi(\theta)q(\theta'\mid\theta)]\}$, donde $m(y)$ se cancela; con una propuesta simétrica, el cociente de las $q$ vale 1 y queda el **Metropolis de paseo aleatorio** (*random-walk Metropolis*).

Una propuesta normal en $p$ cae a veces bajo cero; por eso se usa $\eta=\operatorname{logit}p=\log\frac p{1-p}$, que vive en toda la recta.

**Proposición 7.11** (la posterior en la escala logit). Si $p\mid y\sim\text{Beta}(a,b)$, la densidad de $\eta=\operatorname{logit}p$ es proporcional a $e^{a\eta}/(1+e^\eta)^{a+b}$, y su logaritmo es

$$
\ell(\eta)=a\eta-(a+b)\log(1+e^\eta)+\text{constante}.\tag{7.6}
$$

Con los lotes, $\ell(\eta)=15\eta-400\log(1+e^\eta)$.

**Demostración · [Proposición 7.11](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-jacobiano).** La inversa es $p=e^\eta/(1+e^\eta)$, con $dp/d\eta=p(1-p)$. Por el cambio de variable, la densidad de $\eta$ es $\pi(p\mid y)\,p(1-p)\propto p^{a-1}(1-p)^{b-1}p(1-p)=p^a(1-p)^b$. Con $p=e^\eta/(1+e^\eta)$ y $1-p=1/(1+e^\eta)$, eso es $e^{a\eta}(1+e^\eta)^{-a}(1+e^\eta)^{-b}$. El factor $p(1-p)$ es el **jacobiano**: olvidarlo es el error más común al reparametrizar, y la cadena muestrea entonces Beta(14, 384) en lugar de Beta(15, 385). $\blacksquare$

∎

**Ejemplo 7.12** (Metropolis en los lotes: el tamaño del paso). Desde $p=0{,}03$, con 5000 iteraciones y semilla 2026, el Metropolis de paseo aleatorio en $\eta$ con propuesta $\eta'=\eta+\text{paso}\cdot Z$ da ($\rho_1$ es la autocorrelación de un paso):

| paso | aceptación | media de $p$ | $\rho_1$ | ESS |
|---|---|---|---|---|
| 0,05 | 94,4 % | 0,03627 | 0,977 | 75 |
| 0,3 | 66,5 % | 0,03748 | 0,712 | 783 |
| 1 | 30,6 % | 0,03722 | 0,658 | 859 |
| 3 | 10,3 % | 0,03829 | 0,863 | 376 |

Con paso corto la cadena avanza a pasitos; con paso largo casi todo se rechaza. El mejor está en el medio. Para propuestas normales en dimensión alta, la aceptación óptima es 0,234 (Roberts, Gelman y Gilks, 1997); en una dimensión, cerca de 0,44.

*Diagrama: **Metropolis aplicado a la posterior de los lotes.** El estado es $\eta=\operatorname{logit}p$; se propone $\eta'$ con un paso normal; se compara $\ell(\eta')$ con $\ell(\eta)$, que ya incluye el jacobiano y donde $m(y)$ se canceló; se acepta con un sorteo o se repite el estado, y se guarda $p$. Al costado, la tabla de pasos: ni muy corto ni muy largo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-3))

El **muestreador de Gibbs** (*Gibbs sampler*) sortea cada parámetro de su condicional dado el resto, y siempre acepta. Sirve cuando las condicionales tienen nombre, como en la autonomía de las baterías con previas **independientes** para la media y la varianza: a diferencia de la normal-gamma inversa del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html), la conjunta ya no tiene nombre, pero sus condicionales sí.

**Proposición 7.13** (las condicionales completas de la autonomía). Con $y_i\mid\mu,\sigma^2\sim N(\mu,\sigma^2)$ independientes, $i=1,\dots,n$, y previas independientes $\mu\sim N(\mu_0,\tau_0^2)$ y $\sigma^2\sim\text{GI}(\alpha_0,\beta_0)$ (*inverse gamma*, gamma inversa, GI),

$$
\mu\mid\sigma^2,y\sim N\!\left(\frac{\mu_0/\tau_0^2+n\bar y/\sigma^2}{1/\tau_0^2+n/\sigma^2},\ \frac1{1/\tau_0^2+n/\sigma^2}\right),\qquad
\sigma^2\mid\mu,y\sim\text{GI}\!\left(\alpha_0+\frac n2,\ \beta_0+\frac12\sum_i(y_i-\mu)^2\right).\tag{7.7}
$$

**Demostración · [Proposición 7.13](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-gibbs).** La posterior conjunta es proporcional a

$$
\exp\!\Big\{-\frac{(\mu-\mu_0)^2}{2\tau_0^2}\Big\}\,(\sigma^2)^{-\alpha_0-1}e^{-\beta_0/\sigma^2}\,(\sigma^2)^{-n/2}\exp\!\Big\{-\frac{\sum_i(y_i-\mu)^2}{2\sigma^2}\Big\}.
$$

Como función de $\mu$ con $\sigma^2$ fijo, sobreviven el primer y el último factor. Con $\sum_i(y_i-\mu)^2=\sum_i(y_i-\bar y)^2+n(\mu-\bar y)^2$, el exponente es, salvo constantes, $-\frac12[\mu^2(1/\tau_0^2+n/\sigma^2)-2\mu(\mu_0/\tau_0^2+n\bar y/\sigma^2)]$, y completar el cuadrado da la normal de [(7.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-gibbs): precisión la suma de precisiones, media el promedio de $\mu_0$ y $\bar y$ ponderado por ellas. Como función de $\sigma^2$ con $\mu$ fijo, sobreviven $(\sigma^2)^{-(\alpha_0+n/2)-1}\exp\{-[\beta_0+\frac12\sum(y_i-\mu)^2]/\sigma^2\}$, que es el núcleo de la gamma inversa del enunciado. $\blacksquare$

∎

**Ejemplo 7.14** (Gibbs con la autonomía de las baterías). Las 20 baterías tienen $\bar y=11{,}645$ horas. Con $\mu\sim N(12;\,0{,}3^2)$ y $\sigma^2\sim\text{GI}(2;\,0{,}81)$, las del cap. 2 pero independientes, el Gibbs parte de $(\mu,\sigma^2)=(12,1)$ con semilla 2026. En un ciclo ya está en la zona alta. Con 5000 ciclos, descartando los primeros 500, $E(\mu\mid y)=11{,}7211$, intervalo del 95 % $(11{,}4449;\ 11{,}9940)$, $E(\sigma^2\mid y)=0{,}5264$, y la autocorrelación de un paso en $\mu$ es 0,021: casi muestras independientes. La media queda entre el 11,7552 del modelo con $\sigma=0{,}9$ conocida y el 11,6619 de la normal-gamma inversa del cap. 2.

*Diagrama: **El muestreador de Gibbs como escalera.** Las curvas de nivel de la posterior conjunta de $(\mu,\sigma^2)$ y los primeros catorce ciclos desde $(12,1)$: un tramo horizontal cuando se sortea $\mu$ y uno vertical cuando se sortea $\sigma^2$. Si las dos variables estuvieran muy correlacionadas, la escalera tendría peldaños diminutos; es la razón para muestrear por bloques, como hace el [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html) con los coeficientes de la regresión.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-4))

## Diagnósticos de convergencia: trazas, R-hat y tamaño efectivo de muestra

Ninguna prueba demuestra que una cadena convergió; hay síntomas de que no lo hizo. Se corren varias cadenas desde puntos dispersos y se mira si cuentan la misma historia.

La **traza** (*trace plot*) dibuja cada cadena contra la iteración: sanas, son una banda de ruido encimada; enfermas, suben, bajan o se quedan en niveles distintos. Las primeras iteraciones se descartan: es el **calentamiento** (*warm-up*), que Stan y PyMC usan además para ajustar el paso.

**Definición 7.15** (R-hat partido). Se tienen $M$ cadenas de largo $2N$ después del calentamiento; se parte cada una en dos mitades, que dan $2M$ secuencias de largo $N$, con medias $\bar\theta_j$ y varianzas $s_j^2$. Sean $W=\frac1{2M}\sum_js_j^2$ la varianza **dentro** de las secuencias y $B=\frac N{2M-1}\sum_j(\bar\theta_j-\bar\theta)^2$ la varianza **entre** ellas. El estimador de la varianza posterior que mezcla las dos es $\widehat{\text{var}}^+=\frac{N-1}NW+\frac1NB$, y

$$
\hat R=\sqrt{\widehat{\text{var}}^+/W}.\tag{7.8}
$$

Si las cadenas exploran lo mismo, $\hat R\approx1$; si alguna no ha llegado, $B$ crece y $\hat R>1$. Partirlas detecta además tendencias. El **R-hat** (*potential scale reduction factor*) de Gelman y Rubin (1992) pedía $\hat R<1{,}1$; Vehtari, Gelman, Simpson, Carpenter y Bürkner (2021) lo calculan sobre los rangos de las muestras, para que funcione también con colas pesadas, y piden $\hat R<1{,}01$. Es el que da `az.summary`.

**Ejemplo 7.16** (cuatro cadenas en los lotes). Cuatro cadenas de Metropolis en $\eta$ salen de $p=0{,}005$, $0{,}02$, $0{,}08$ y $0{,}2$, con semillas 2026 a 2029. Con paso 0,05, el R-hat partido es 1,689 a las 200 iteraciones y 1,040 a las 2000: todavía no. Con paso 0,5, 1,036 a las 200 y 1,004 a las 2000: listo.

*Diagrama: **Trazas que no se juntan y trazas que sí.** A la izquierda, paso 0,05 y 200 iteraciones: cada cadena se arrastra desde su punto de partida y el R-hat es 1,69. A la derecha, paso 0,5 y 2000 iteraciones: en pocas decenas de pasos las cuatro forman una sola banda alrededor de 0,0375 y el R-hat es 1,004.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-5))

> **Laboratorio interactivo: Cuatro cadenas desde puntos distintos: mira las trazas mezclarse y el R-hat bajar hacia 1**
>
> El laboratorio corre en vivo cuatro cadenas de Metropolis sobre la posterior de los lotes, desde $p=0{,}005$, $0{,}02$, $0{,}08$ y $0{,}2$. Mueve el tamaño del paso y el número de iteraciones. Arriba se dibujan las trazas; abajo, el R-hat partido calculado con la segunda mitad de lo que va corrido, con la línea de 1,01. La lectura da la aceptación, la media contra la exacta 0,0375 y, al terminar, el ESS. Encuentra el paso más corto con el que el R-hat baja de 1,01 en 2000 iteraciones, y un paso tan largo que vuelva a subir.
>
> Cada cadena es Metropolis en η = logit p con la posterior Beta(15, 385). El R-hat descarta la primera mitad (el calentamiento), parte cada cadena en dos y compara la varianza entre las ocho mitades con la de dentro.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-2

**Definición 7.17** (tamaño efectivo de muestra de una cadena). Si la cadena estacionaria tiene autocorrelaciones $\rho_k=\operatorname{Corr}(\theta^{(s)},\theta^{(s+k)})$, el **tamaño efectivo de muestra** (*effective sample size*, ESS) es

$$
\text{ESS}=\frac S{1+2\sum_{k=1}^\infty\rho_k},\tag{7.9}
$$

el número de muestras independientes que darían la misma varianza del promedio, y el error estándar de Monte Carlo de la media es $\sigma/\sqrt{\text{ESS}}$.

**Proposición 7.18** (el ESS de una cadena autorregresiva). Si $\theta^{(s)}$ es estacionaria con varianza $\sigma^2$ y $\rho_k=\rho^k$, con $|\rho|<1$ (el caso AR(1)), entonces $S\operatorname{Var}(\bar\theta_S)\to\sigma^2\frac{1+\rho}{1-\rho}$ y $\text{ESS}=S\,\frac{1-\rho}{1+\rho}$.

**Demostración · [Proposición 7.18](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-ar1).** $\operatorname{Var}(\sum_s\theta^{(s)})=\sum_s\sum_t\operatorname{Cov}(\theta^{(s)},\theta^{(t)})=\sigma^2\big[S+2\sum_{k=1}^{S-1}(S-k)\rho^k\big]$, porque hay $S-k$ pares a distancia $k$. Al dividir por $S^2$ y multiplicar por $S$: $S\operatorname{Var}(\bar\theta_S)=\sigma^2\big[1+2\sum_{k=1}^{S-1}(1-k/S)\rho^k\big]$. Cada término tiende a $\rho^k$ y está acotado por $|\rho|^k$, sumable, así que la suma tiende a $\sum_{k\ge1}\rho^k=\rho/(1-\rho)$ y el corchete a $1+2\rho/(1-\rho)=(1+\rho)/(1-\rho)$. Igualar $\sigma^2(1+\rho)/[S(1-\rho)]$ con $\sigma^2/\text{ESS}$ da el ESS del enunciado, que es [(7.9)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-ess) con $\sum_k\rho^k=\rho/(1-\rho)$. $\blacksquare$

∎

Con $\rho=0{,}9$, mil iteraciones valen 52,6 independientes; con $\rho=0{,}99$, cinco. La suma de [(7.9)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-ess) se corta donde las autocorrelaciones se vuelven ruido (Geyer, 1992). Vehtari y coautores separan el **ESS de bulto** (*bulk*), para medias y medianas, del **ESS de cola** (*tail*), para los cuantiles 5 % y 95 %, y piden al menos 400 de cada uno con cuatro cadenas.

*Diagrama: **La autocorrelación decide cuánto vale la cadena.** Las autocorrelaciones de dos cadenas de 5000 iteraciones en los lotes. Con paso 0,05 empiezan en 0,98 y siguen por encima de 0,3 a los 40 retardos: ESS 75. Con paso 1 empiezan en 0,66 y se apagan hacia el retardo 10: ESS 859.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-6))

*Diagrama: **Qué hacer después de muestrear.** Cuatro preguntas en orden: ¿divergencias? (subir `target_accept` y, si siguen, reparametrizar); ¿algún R-hat mayor que 1,01? (mirar las trazas: otra moda apunta a un problema de identificación del [cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html); si solo mezclan despacio, más iteraciones); ¿ESS de bulto o de cola menor que 400? (más muestras); ¿avisos de profundidad máxima o de energía? (reparametrizar o reescalar). Si todo pasa, la comprobación predictiva posterior del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html), y recién entonces se usa la posterior.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-7))

## Más allá del paseo aleatorio: muestreadores de Langevin, Monte Carlo hamiltoniano y NUTS

> **Imagínalo así.** Una canica dentro de un tazón no salta al azar: rueda, gana velocidad al bajar, la pierde al subir y recorre una curva larga que sigue la forma del tazón. Si el tazón es la posterior al revés, hondo donde la probabilidad es alta, empujar la canica es una manera de llegar lejos sin salir de la zona probable.

Las propuestas que usan el **gradiente** de $\log\tilde\pi$ saben hacia dónde sube la posterior. La más simple es el **algoritmo de Langevin ajustado por Metropolis** (*Metropolis-adjusted Langevin algorithm*, MALA), de Roberts y Tweedie (1996): propone $\theta'=\theta+\frac{\varepsilon^2}2\nabla\log\tilde\pi(\theta)+\varepsilon Z$, un paso hacia arriba más ruido, y corrige con Metropolis-Hastings, porque esa propuesta no es simétrica.

**Definición 7.19** (Monte Carlo hamiltoniano). Se agrega un **momento** $r$, independiente de $\theta$, con $r\sim N(0,M)$, y se define la energía $H(\theta,r)=U(\theta)+\frac12r^\top M^{-1}r$, con $U=-\log\tilde\pi$ la energía potencial. La densidad conjunta es $\propto e^{-H}$, cuya marginal en $\theta$ es la posterior. Cada iteración del **Monte Carlo hamiltoniano** (*Hamiltonian Monte Carlo*, HMC) sortea un momento nuevo, recorre $L$ pasos del **salto de rana** (*leapfrog*) de tamaño $\varepsilon$,

$$
r\leftarrow r-\tfrac\varepsilon2\nabla U(\theta),\qquad \theta\leftarrow\theta+\varepsilon M^{-1}r,\qquad r\leftarrow r-\tfrac\varepsilon2\nabla U(\theta),\tag{7.10}
$$

y acepta el punto final $(\theta^*,r^*)$ con probabilidad $\min\{1,\exp[H(\theta,r)-H(\theta^*,r^*)]\}$.

El salto de rana integra las ecuaciones de Hamilton con error; la aceptación lo corrige.

**Proposición 7.20** (el salto de rana conserva el volumen y es reversible). Cada paso [(7.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-leapfrog) es una transformación de $(\theta,r)$ con jacobiano de determinante 1, y si se aplica a $(\theta^*,-r^*)$ devuelve $(\theta,-r)$. Por eso la regla de aceptación de la definición deja invariante la densidad $\propto e^{-H}$.

**Demostración · [Proposición 7.20](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-leapfrog).** **Volumen.** El paso se compone de tres cortes. El primero, $(\theta,r)\mapsto(\theta,r-\frac\varepsilon2\nabla U(\theta))$, tiene jacobiano $\begin{pmatrix}I&0\\-\frac\varepsilon2\nabla^2U&I\end{pmatrix}$, triangular con unos en la diagonal: determinante 1. El segundo, $(\theta,r)\mapsto(\theta+\varepsilon M^{-1}r,r)$, tiene $\begin{pmatrix}I&\varepsilon M^{-1}\\0&I\end{pmatrix}$: determinante 1. El tercero es como el primero. El determinante de la composición es el producto, 1, y lo mismo para $L$ pasos.

**Reversibilidad.** Sea $(\theta_1,r_1)$ el resultado de un paso desde $(\theta_0,r_0)$, con $r_{1/2}=r_0-\frac\varepsilon2\nabla U(\theta_0)$, $\theta_1=\theta_0+\varepsilon M^{-1}r_{1/2}$ y $r_1=r_{1/2}-\frac\varepsilon2\nabla U(\theta_1)$. Desde $(\theta_1,-r_1)$: el primer corte da $-r_1-\frac\varepsilon2\nabla U(\theta_1)=-r_{1/2}$; el segundo, $\theta_1-\varepsilon M^{-1}r_{1/2}=\theta_0$; el tercero, $-r_{1/2}-\frac\varepsilon2\nabla U(\theta_0)=-r_0$. Se llega a $(\theta_0,-r_0)$, y por inducción vale para $L$ pasos.

**Invariancia.** La propuesta «$L$ saltos y cambiar el signo del momento» es entonces una involución que conserva el volumen: la densidad de proponer $(\theta^*,-r^*)$ desde $(\theta,r)$ es la misma que la de volver. En la razón de Metropolis-Hastings los términos de la propuesta se cancelan y queda $e^{-H(\theta^*,r^*)}/e^{-H(\theta,r)}$, porque $H$ es par en $r$. La propuesta con esa aceptación cumple el balance detallado respecto de $e^{-H}$, y sortear un momento nuevo de su condicional exacta también la deja invariante (Neal, 2011). $\blacksquare$

∎

La ventaja crece con la dimensión $d$. Para que la aceptación no se desplome, el paso del paseo aleatorio debe achicarse como $d^{-1/2}$, el de MALA como $d^{-1/3}$ y el del hamiltoniano como $d^{-1/4}$, con aceptaciones óptimas de 0,234, 0,574 y 0,651 (Roberts y Rosenthal, 1998; Beskos y coautores, 2013). Con mil parámetros, el paseo aleatorio necesita del orden de mil veces más iteraciones que con uno; el hamiltoniano, menos de seis veces más saltos de rana.

**Ejemplo 7.21** (la banana). La densidad de tipo Rosenbrock $\pi(x,y)\propto\exp\{-\frac12[x^2+4(y-x^2)^2]\}$ tiene forma de banana: $x\sim N(0,1)$ y, dado $x$, $y\sim N(x^2;\,0{,}5^2)$, así que $E(y)=1$. Con 2000 iteraciones desde el origen y semilla 2026, el paseo aleatorio con paso 0,5 acepta el 54,4 %, estima $E(y)\approx0{,}711$ y su ESS en $y$ es 44. El hamiltoniano con $\varepsilon=0{,}1$ y $L=15$ acepta el 98,4 %, estima 0,975 y su ESS es 320. Pero gastó 30 000 gradientes contra 2000 evaluaciones, y en dos dimensiones, por evaluación, el paseo no pierde: la diferencia aparece con cientos de parámetros.

Si $\varepsilon$ es grande para la curvatura, el salto de rana se sale de la zona probable y $H$ explota: es una **divergencia** (*divergent transition*). Stan y PyMC las reportan porque señalan regiones inexploradas, como el cuello del embudo de Neal del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html).

Con $L$ corto se vuelve paseo aleatorio; con $L$ largo, la trayectoria da la vuelta y regresa. El **NUTS** (*No-U-Turn Sampler*) de Hoffman y Gelman (2014) lo elige solo: duplica la trayectoria hacia adelante y hacia atrás hasta que empieza a dar la vuelta, y muestrea un punto de ella de modo que se conserve el balance. Durante el calentamiento ajusta $\varepsilon$ para que la aceptación media sea `target_accept` (0,8 por omisión) y estima la matriz de masa $M$ con las varianzas de la posterior.

*Diagrama: **Paseo aleatorio contra trayectoria hamiltoniana sobre la banana.** A la izquierda, las primeras 60 iteraciones del paseo aleatorio: pasos cortos, muchos repetidos, y la cadena atrapada en un brazo. A la derecha, las primeras 12 iteraciones del hamiltoniano, con sus trayectorias del salto de rana punteadas: curvas largas que siguen la forma de la banana y llegan lejos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-8))

> **Laboratorio interactivo: Paseo aleatorio frente a Monte Carlo hamiltoniano sobre una posterior en forma de banana**
>
> El laboratorio corre en vivo 2000 iteraciones de los dos métodos sobre la banana, con la misma semilla. Mueve el paso del paseo aleatorio, el $\varepsilon$ del salto de rana y el número de saltos $L$. Los dos paneles dibujan las muestras sobre la banana sombreada, los últimos pasos del paseo y la última trayectoria hamiltoniana; la lectura da las aceptaciones, $E(x)$, $E(y)$ y la desviación de $y$ contra los exactos 0, 1 y 1,5, el ESS y el ESS por cada mil evaluaciones. Sube $\varepsilon$ hasta que aparezcan divergencias y mira dónde se salen las trayectorias; después baja $L$ a 1 y compara el hamiltoniano con MALA.
>
> π(x, y) ∝ exp{−½[x² + 4(y − x²)²]}: x es normal estándar e y, dado x, es normal de media x² y desviación 0,5. Exactos: E(x) = 0, E(y) = 1, de(y) = 1,5. Cada iteración del hamiltoniano evalúa L gradientes; la del paseo, una densidad.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-3

## Lenguajes de programación probabilística: Stan y PyMC

Un **lenguaje de programación probabilística** (*probabilistic programming language*, PPL) deja al usuario escribir el modelo; el sistema construye $\log\tilde\pi$, calcula sus gradientes por **diferenciación automática** (*automatic differentiation*), transforma los parámetros restringidos a toda la recta con su jacobiano, como en [Proposición 7.11](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-jacobiano), corre NUTS en varias cadenas y entrega las muestras.

**Stan** (Carpenter y coautores, 2017) tiene su propio lenguaje, que se compila a C++; se usa desde Python con `cmdstanpy`, desde R con `rstan` o `cmdstanr`, y a través de `brms` con fórmulas de R ([cap. 10](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html)). Los lotes en Stan:

```
data {
  int<lower=0> J;
  array[J] int<lower=0> n;
  array[J] int<lower=0> y;
}
parameters {
  real<lower=0, upper=1> p;
}
model {
  p ~ beta(3, 97);
  y ~ binomial(n, p);
}
```

**PyMC** (Salvatier, Wiecki y Fonnesbeck, 2016) escribe el modelo en Python sobre PyTensor; **NumPyro**, sobre JAX, de Google. Los resultados se analizan con **ArviZ**: `az.summary` da medias, intervalos, R-hat y ESS; `az.plot_trace`, las trazas; `az.loo` y `az.compare`, los criterios del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

*Diagrama: **El flujo de trabajo bayesiano en un lenguaje probabilístico.** Arriba, escribir el modelo, elegir la previa, revisarla con la predictiva previa ([cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html)) y ajustar con NUTS. Abajo, diagnosticar, comparar los datos con réplicas de la predictiva posterior y decidir ([cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html)). Las flechas punteadas devuelven al modelo cuando la previa predictiva es absurda o los datos no se parecen a las réplicas, y al ajuste cuando falla el diagnóstico.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-9))

### Práctica (en la terminal): Los seis lotes en PyMC contra la posterior exacta

Vas a muestrear con NUTS la posterior beta-binomial de los lotes y compararla con la exacta Beta(15, 385) del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html). Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `lotes_pymc.py` en la carpeta.

```
"""Los seis lotes en PyMC: muestrear la posterior beta-binomial y compararla con la exacta Beta(15, 385).

Uso: python lotes_pymc.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pymc as pm
from scipy import stats
from celdas import cargar

d = cargar("lotes")
print(d)

with pm.Model() as modelo:
    p = pm.Beta("p", alpha=3, beta=97)                     # la previa de la fábrica
    pm.Binomial("y", n=d["celdas"].to_numpy(), p=p, observed=d["defectuosas"].to_numpy())
    t0 = time.perf_counter()
    idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026)
    print(f"Tiempo de muestreo: {time.perf_counter() - t0:.1f} s")

resumen = az.summary(idata, var_names=["p"], ci_prob=0.95, ci_kind="eti", round_to=4)
print(resumen.T)                                            # R-hat, ESS de bulto y de cola, error de Monte Carlo

muestras = idata.posterior["p"].to_numpy().ravel()
exacta = stats.beta(15, 385)                                # la posterior del cap. 2
print(f"media  muestreada {muestras.mean():.4f}   exacta {exacta.mean():.4f}")
print(f"de     muestreada {muestras.std(ddof=1):.4f}   exacta {exacta.std():.4f}")
print("2,5 % y 97,5 %: muestreados", np.round(np.quantile(muestras, [0.025, 0.975]), 4),
      " exactos", np.round(exacta.ppf([0.025, 0.975]), 4))
print(f"P(p > 0,03): muestreada {(muestras > 0.03).mean():.4f}   exacta {exacta.sf(0.03):.4f}")

malla = np.linspace(0.005, 0.08, 400)
fig, ejes = plt.subplots(1, 2, figsize=(11, 4))
for c in range(4):
    ejes[0].plot(idata.posterior["p"].sel(chain=c), lw=0.6, label=f"cadena {c + 1}")
ejes[0].set_xlabel("iteración")
ejes[0].set_ylabel("p")
ejes[0].set_title("Trazas de las cuatro cadenas")
ejes[0].legend(fontsize=8)
ejes[1].hist(muestras, bins=50, density=True, alpha=0.5, label="muestras de PyMC")
ejes[1].plot(malla, exacta.pdf(malla), lw=2, label="exacta Beta(15, 385)")
ejes[1].set_xlabel("p")
ejes[1].legend()
ejes[1].set_title("Histograma contra la posterior exacta")
plt.tight_layout()
plt.savefig("lotes_pymc.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python lotes_pymc.py
```

**Qué observar:** PyMC elige NUTS («NUTS: [p]») y muestrea en la escala logit sin que se lo pidas. El resumen da R-hat 1,0009, ESS de bulto 1831 y de cola 2704 de las 4000 muestras, y error de Monte Carlo de la media 0,0002. La media muestreada es 0,0372 contra 0,0375 exacta, la desviación 0,0095 en las dos, el intervalo de colas iguales $(0{,}0205;\ 0{,}0580)$ contra $(0{,}0212;\ 0{,}0582)$ y $P(p>0{,}03)$ 0,7782 contra 0,7775: las diferencias caben en dos errores de Monte Carlo. Las trazas forman una sola banda y el histograma sigue a la curva. En la máquina de prueba, con Windows, el muestreo tardó entre 2,6 y 6,4 segundos y el programa completo unos 14: anota el tiempo de la tuya.

**Observación 7.22** (PyMC sin compilador de C). En Windows sin compilador de C, PyTensor avisa «g++ not available» y calcula en Python puro, más despacio. Aquí no importa; en los modelos jerárquicos del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), usa pocas muestras (`draws=1000, tune=1000`). El resultado no cambia, solo el tiempo.

## Inferencia variacional como alternativa rápida

> **Imagínalo así.** Un sastre apurado no corta un traje a la medida: elige de la percha la talla que mejor queda, y la entrega en minutos. La inferencia variacional escoge, de una familia de distribuciones fáciles, la que más se parece a la posterior.

**Definición 7.23** (inferencia variacional). Dada una familia $\mathcal Q$ de densidades fáciles, la **inferencia variacional** (*variational inference*) busca

$$
q^*=\arg\min_{q\in\mathcal Q}\operatorname{KL}\big(q\,\|\,\pi(\cdot\mid y)\big),\qquad \operatorname{KL}(q\,\|\,\pi)=\int q(\theta)\log\frac{q(\theta)}{\pi(\theta\mid y)}\,d\theta,
$$

la divergencia de Kullback-Leibler (KL) de [Teoría de la información](https://aaramirez.github.io/teoria-de-la-informacion/03-informacion-mutua-y-divergencia.html). Si $\mathcal Q$ son las densidades que factorizan, $q(\theta)=\prod_jq_j(\theta_j)$, se llama de **campo medio** (*mean field*).

**Teorema 7.24** (la cota inferior de la evidencia). Para toda densidad $q$ con $q>0$ solo donde $\tilde\pi>0$,

$$
\log m(y)=\underbrace{E_q[\log p(y,\theta)]-E_q[\log q(\theta)]}_{\text{ELBO}(q)}+\operatorname{KL}\big(q\,\|\,\pi(\cdot\mid y)\big),\tag{7.11}
$$

con $p(y,\theta)=p(y\mid\theta)\pi(\theta)$. Minimizar la KL equivale a maximizar la **cota inferior de la evidencia** (*evidence lower bound*, ELBO), que solo usa $\tilde\pi$ y, como la KL es no negativa, nunca pasa de $\log m(y)$.

**Demostración · [Teorema 7.24](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-elbo).** Para todo $\theta$, de [(7.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-posterior), $\log m(y)=\log p(y,\theta)-\log\pi(\theta\mid y)$. Suma y resta $\log q(\theta)$: $\log m(y)=[\log p(y,\theta)-\log q(\theta)]+[\log q(\theta)-\log\pi(\theta\mid y)]$. El lado izquierdo no depende de $\theta$; toma la esperanza bajo $q$ de los dos lados. El primer corchete da el ELBO y el segundo, la KL. La KL es mayor o igual que cero por la desigualdad de Jensen aplicada al logaritmo, que es cóncavo: $-\operatorname{KL}=E_q[\log(\pi/q)]\le\log E_q[\pi/q]\le\log1=0$. $\blacksquare$

∎

Esta KL castiga poner masa de $q$ donde la posterior casi no tiene, y no castiga dejar sin cubrir una zona donde sí tiene: $q^*$ tiende a ser **más angosta** que la posterior.

**Proposición 7.25** (el campo medio subestima la varianza). Si la posterior es $N(\mu,\Sigma)$ en dos dimensiones, con precisión $\Lambda=\Sigma^{-1}$ y correlación $\rho$, la aproximación de campo medio óptima es $q_j=N(\mu_j,1/\Lambda_{jj})$, y $1/\Lambda_{jj}=\sigma_j^2(1-\rho^2)$: la varianza marginal se subestima en el factor $1-\rho^2$.

**Demostración · [Proposición 7.25](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-campo-medio).** Con $q=q_1q_2$, el ELBO como función de $q_1$ con $q_2$ fija es $E_{q_1}\{E_{q_2}[\log\pi(\theta\mid y)]\}-E_{q_1}[\log q_1]+\text{constante}$, que es $-\operatorname{KL}(q_1\|g)$ más una constante, con $\log g(\theta_1)=E_{q_2}[\log\pi(\theta\mid y)]$ normalizada; se maximiza con $q_1=g$. Con $\log\pi=-\frac12(\theta-\mu)^\top\Lambda(\theta-\mu)+c$, $E_{q_2}[\log\pi]=-\frac12\Lambda_{11}(\theta_1-\mu_1)^2-\Lambda_{12}(\theta_1-\mu_1)(m_2-\mu_2)+c'$, con $m_2$ la media de $q_2$. Es cuadrático en $\theta_1$ con coeficiente $-\frac12\Lambda_{11}$: $q_1$ es normal con varianza $1/\Lambda_{11}$ y media $\mu_1-\frac{\Lambda_{12}}{\Lambda_{11}}(m_2-\mu_2)$. Lo mismo para $q_2$. El punto fijo de las dos medias es $m=\mu$. Invirtiendo la matriz de $2\times2$, $\Lambda_{11}=\sigma_2^2/\det\Sigma=\sigma_2^2/[\sigma_1^2\sigma_2^2(1-\rho^2)]=1/[\sigma_1^2(1-\rho^2)]$. $\blacksquare$

∎

Con $\rho=0{,}9$, la desviación de cada marginal sale al 43,6 % de la verdadera. La **inferencia variacional automática** (*automatic differentiation variational inference*, ADVI) de Kucukelbir y coautores (2017) generaliza el ejemplo: lleva los parámetros a toda la recta, como en [Proposición 7.11](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#bay07-jacobiano), usa normales de campo medio y maximiza el ELBO con gradientes estocásticos. En PyMC es `pm.fit(method="advi")`; en Stan, `variational` y el más reciente `pathfinder`.

**Ejemplo 7.26** (una normal en logit para tres posteriores). Para cada posterior, la normal $q=N(m,s^2)$ en $\eta=\operatorname{logit}p$ que maximiza el ELBO, calculado con cuadratura de Gauss-Hermite:

|  | lotes | planta 3 | planta 6 |
|---|---|---|---|
| posterior | Beta(15, 385) | Beta(3, 100) | Beta(1, 9) |
| $q$ en logit: media; de | −3,2772; 0,2635 | −3,6683; 0,5892 | −2,6484; 1,1198 |
| exacta en logit: media; de | −3,2776; 0,2675 | −3,6774; 0,6364 | −2,7179; 1,3276 |
| 95 % exacto en $p$ | 0,0212 a 0,0582 | 0,0061 a 0,0690 | 0,0028 a 0,3363 |
| 95 % de $q$ en $p$ | 0,0220 a 0,0595 | 0,0080 a 0,0749 | 0,0078 a 0,3885 |
| KL | 0,0049 | 0,0250 | 0,0531 |

Con 300 celdas la normal casi coincide; con pocas, la posterior en logit tiene una cola izquierda larga y $q$ la corta: desviación 1,12 contra 1,33, y el extremo inferior casi triple del verdadero.

*Diagrama: **La normal variacional y lo que no ve.** A la izquierda, la posterior de la planta 6 en la escala logit, con su cola larga hacia la izquierda, y la normal que maximiza el ELBO, más angosta. A la derecha, los intervalos del 95 % en la escala de $p$, exactos contra variacionales: con los lotes casi iguales, con la planta 6 desplazados.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-diagrama-10))

> **Laboratorio interactivo: Inferencia variacional: ajusta una normal a una posterior asimétrica y mira cuánto se quedan cortas sus colas frente a las muestras de MCMC**
>
> Elige una de las tres posteriores y la escala del dibujo (logit o $p$). Mueve la media y la desviación de la normal $q$ y mira el ELBO, o deja que «Maximizar el ELBO» las suba por gradiente. La gráfica pone la posterior exacta, la $q$ y el histograma de 4000 muestras de una cadena de Metropolis; la lectura compara los intervalos del 95 % exacto, variacional y de MCMC, y la masa de $q$ en cada cola. Con la planta 6, ¿qué cola se queda corta? Pasa a la escala de $p$: ¿por qué la cola derecha de $q$ ahora sobra?
>
> Planta 6: 0 de 8 con previa uniforme; planta 3: 0 de 3 con la previa Beta(3, 97); lotes: 12 de 300. q = N(m, s²) en η = logit p, como hace la inferencia variacional automática de Stan y PyMC. ELBO = E_q[log π(η | y)] + H(q); aquí la posterior está normalizada, así que ELBO = −KL(q ‖ π) y el máximo posible es 0.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#07-lab-5

La inferencia variacional sirve cuando los datos son muchos y el tiempo poco (modelos de temas, autocodificadores variacionales, redes neuronales bayesianas), pero no garantiza su error: conviene contrastarla con MCMC antes de confiar en sus colas.

> **En la práctica.** **Dónde corre la computación bayesiana.** Stan está detrás de Prophet, la biblioteca de pronósticos de Meta, y de la farmacometría de Torsten; PyMC sostiene PyMC-Marketing, con modelos de mezcla de medios para repartir presupuestos de publicidad; NumPyro corre en tarjetas gráficas. El muestreo de importancia vive en la validación LOO con PSIS de `az.loo` y en los filtros de partículas, parientes no normales del filtro de Kalman del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html). Una fábrica como Celdas Ejemplo los correría cada noche: si un R-hat pasa de 1,01, el reporte no sale.

## Ejercicios

**Ejercicio 7.1** ★☆☆. Con muestras directas de Beta(15, 385), ¿cuántas hacen falta para estimar $P(p>0{,}03\mid y)=0{,}7775$ con error estándar 0,005? ¿Y para la media, 0,0375 con desviación 0,0095, con error estándar 0,0001?

**Pista.** $S=\sigma_h^2/\text{MCSE}^2$, con $\sigma_h^2=P(1-P)$ para la probabilidad.

**Solución.** Para la probabilidad, $0{,}7775\cdot0{,}2225/0{,}005^2=0{,}1730/0{,}000025=6920$. Para la media, $0{,}0095^2/0{,}0001^2=9025$.

**Ejercicio 7.2** ★☆☆. La tasa de fallas diarias de la fábrica tiene posterior Gamma(132, 62) ([cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html)). Escribe la log-densidad, salvo constantes, de $\eta=\log\lambda$, la que usaría un Metropolis en toda la recta.

**Pista.** $\lambda=e^\eta$ y $d\lambda/d\eta=e^\eta$.

**Solución.** La densidad de $\eta$ es $\lambda^{131}e^{-62\lambda}\cdot\lambda$ con $\lambda=e^\eta$: $\ell(\eta)=132\eta-62e^\eta$. Sin el jacobiano saldría $131\eta-62e^\eta$, que es la de Gamma(131, 62).

**Ejercicio 7.3** ★★☆. Demuestra que $\widehat{\text{ESS}}=(\sum_sw_s)^2/\sum_sw_s^2$ está entre 1 y $S$, que vale $S$ si y solo si todos los pesos son iguales y que vale 1 si un solo peso es distinto de cero.

**Pista.** Cauchy-Schwarz con los vectores $(w_1,\dots,w_S)$ y $(1,\dots,1)$; para la cota inferior, $(\sum w_s)^2\ge\sum w_s^2$ cuando los pesos son no negativos.

**Solución.** Por Cauchy-Schwarz, $(\sum w_s\cdot1)^2\le\sum w_s^2\cdot S$, con igualdad si y solo si $w$ es proporcional a $(1,\dots,1)$: $\widehat{\text{ESS}}\le S$. Como los pesos son no negativos, $(\sum w_s)^2=\sum w_s^2+\sum_{s\neq t}w_sw_t\ge\sum w_s^2$, así que $\widehat{\text{ESS}}\ge1$, con igualdad si y solo si todos los productos cruzados son cero, es decir, un solo peso positivo.

**Ejercicio 7.4** ★★★. Cuatro mitades de cadena de largo $N=100$ tienen medias 0,030; 0,035; 0,040 y 0,045 y la misma varianza 0,0001. Calcula el R-hat partido.

**Pista.** $B=N\cdot\text{varianza muestral de las medias}$, $\widehat{\text{var}}^+=\frac{N-1}NW+\frac BN$.

**Solución.** Las medias tienen media 0,0375 y varianza muestral $(2\cdot0{,}0075^2+2\cdot0{,}0025^2)/3=4{,}1667\cdot10^{-5}$, así que $B=0{,}0041667$ y $B/N=4{,}1667\cdot10^{-5}$. $\widehat{\text{var}}^+=0{,}99\cdot0{,}0001+0{,}0000417=1{,}4067\cdot10^{-4}$ y $\hat R=\sqrt{1{,}4067}=1{,}186$.: las cadenas no se han mezclado.

**Ejercicio 7.5** ★★★. Demuestra que la dinámica exacta de Hamilton, $\dot\theta=\partial H/\partial r$, $\dot r=-\partial H/\partial\theta$, conserva $H$, y que el salto de rana de un paso aplicado a $U(\theta)=\theta^2/2$ con $M=1$ es la transformación lineal $\begin{pmatrix}1-\varepsilon^2/2&\varepsilon\\-\varepsilon+\varepsilon^3/4&1-\varepsilon^2/2\end{pmatrix}$, de determinante 1. ¿Para qué $\varepsilon$ las trayectorias explotan?

**Pista.** Deriva $H(\theta(t),r(t))$ con la regla de la cadena. Para lo segundo, compón los tres cortes con $\nabla U(\theta)=\theta$. Una matriz de determinante 1 tiene autovalores acotados si y solo si su traza está en $[-2,2]$.

**Solución.** $\frac{dH}{dt}=\frac{\partial H}{\partial\theta}\dot\theta+\frac{\partial H}{\partial r}\dot r=\frac{\partial H}{\partial\theta}\frac{\partial H}{\partial r}-\frac{\partial H}{\partial r}\frac{\partial H}{\partial\theta}=0$. Con $U'=\theta$: $r_{1/2}=r-\frac\varepsilon2\theta$, $\theta_1=\theta+\varepsilon r_{1/2}=(1-\frac{\varepsilon^2}2)\theta+\varepsilon r$, $r_1=r_{1/2}-\frac\varepsilon2\theta_1=(-\varepsilon+\frac{\varepsilon^3}4)\theta+(1-\frac{\varepsilon^2}2)r$. El determinante es $(1-\frac{\varepsilon^2}2)^2-\varepsilon(-\varepsilon+\frac{\varepsilon^3}4)=1$. La traza es $2-\varepsilon^2$, que sale de $[-2,2]$ si $\varepsilon>2$: entonces un autovalor tiene módulo mayor que 1 y las trayectorias crecen sin límite, que es una divergencia.

**Ejercicio 7.6** ★★★. Si la posterior es $N(\mu,\sigma^2)$ en una dimensión y $q=N(m,s^2)$, demuestra que $\text{ELBO}(m,s)=\log m(y)-\frac{(m-\mu)^2+s^2}{2\sigma^2}+\log\frac s\sigma+\frac12$ y que se maximiza en $m=\mu$, $s=\sigma$. ¿Por qué en el ejemplo de la planta 6 la $q$ óptima no coincide con la posterior?

**Pista.** $\text{ELBO}=\log m(y)-\operatorname{KL}(q\|\pi)$ y la KL entre normales es $\log\frac\sigma s+\frac{s^2+(m-\mu)^2}{2\sigma^2}-\frac12$.

**Solución.** Sustituyendo la KL en [(7.11)](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html#eq:bay07-elbo) sale la fórmula. La derivada en $m$ es $-(m-\mu)/\sigma^2$, nula en $m=\mu$; en $s$, $-s/\sigma^2+1/s$, nula en $s=\sigma$, y el ELBO vale $\log m(y)$: la KL es cero porque la familia contiene a la posterior. Con la planta 6 la posterior en logit es asimétrica: ninguna normal la alcanza y la óptima tiene KL 0,0531.

## Con la IA

### Prompt para la IA: Mi cadena no converge

```
Te voy a pasar la salida de `az.summary` y la descripción de las trazas de un modelo que ajusté en PyMC (o Stan): R-hat, ESS de bulto y de cola, número de divergencias y los avisos que dio el muestreador. Recorre conmigo, en orden, qué puede estar pasando (paso, identificación, multimodalidad, embudo, escalas), qué miraría primero y qué cambio probaría en el modelo antes de pedir más iteraciones. No me des el modelo corregido: hazme preguntas.
```

### Prompt para la IA: Revisa mi demostración del ELBO

```
Te voy a pasar mi deducción de que el logaritmo de la evidencia es igual al ELBO más la divergencia de Kullback-Leibler entre q y la posterior, y de que por eso el ELBO es una cota inferior. Revisa cada igualdad, en particular dónde tomo esperanzas y por qué la KL es no negativa. Señala el primer paso que no se sostiene, sin darme la demostración completa.
```

## La idea clave

La posterior casi nunca tiene fórmula, porque su constante de normalización es una integral sin solución cerrada. Con muestras directas, el error baja como $\sigma/\sqrt S$ en cualquier dimensión; con muestreo de importancia, cada muestra pesa lo que la posterior la prefiere, si las colas de la propuesta cubren las de la posterior. Si no alcanza, una cadena de Metropolis, de Gibbs o hamiltoniana camina por la posterior; el R-hat compara cadenas que salieron de lugares distintos y el ESS descuenta la autocorrelación. Stan y PyMC lo hacen con NUTS desde la sola descripción del modelo, y la inferencia variacional cambia exactitud por rapidez. Con los lotes, todos los caminos llegaron a 0,0375. **La posterior se conoce por sus muestras, y una muestra solo vale si las cadenas convergieron.**

## Pruébate

### Pruébate

- **¿Por qué la constante $m(y)$ no hace falta en Metropolis-Hastings ni en el muestreo de importancia autonormalizado?**
  Respuesta: Porque aparece arriba y abajo en la razón de aceptación o en el cociente de los pesos, y se cancela.
- **¿Cuántas muestras más hacen falta para dividir por 10 el error de Monte Carlo?**
  Respuesta: Cien veces más, porque el error baja como $1/\sqrt S$.
- **¿Qué condición debe cumplir la propuesta del muestreo de importancia?**
  Respuesta: Ser positiva donde la posterior lo es y tener colas más gruesas que ella.
- **¿Qué indica un R-hat de 1,2?**
  Respuesta: Que las cadenas todavía no exploran la misma distribución: no se deben usar las muestras.
- **¿Qué es una divergencia en Monte Carlo hamiltoniano?**
  Respuesta: Una trayectoria del salto de rana en que la energía explota porque el paso es grande para la curvatura de esa zona.
- **¿Por qué la inferencia variacional suele dar intervalos demasiado angostos?**
  Respuesta: Porque minimiza $\operatorname{KL}(q\|\pi)$, que no castiga dejar colas sin cubrir.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Cómo se estima la evidencia $m(y)$ con el muestreo puente (*bridge sampling*) o la integración termodinámica, y por qué el estimador de la media armónica tiene fama de ser el peor del mundo?
   Pista: busca «bridge sampling marginal likelihood harmonic mean estimator».
2. ¿Qué es el Monte Carlo hamiltoniano en variedades de Riemann y qué problema del embudo resuelve?
   Pista: busca «Riemann manifold Hamiltonian Monte Carlo Girolami Calderhead».
3. ¿Cómo funciona el Monte Carlo secuencial (*sequential Monte Carlo*) con temperaturas, y por qué maneja posteriores con varias modas?
   Pista: busca «sequential Monte Carlo samplers tempering Del Moral Doucet Jasra».
4. ¿Qué son los flujos normalizadores (*normalizing flows*) y cómo amplían la familia de la inferencia variacional?
   Pista: busca «variational inference with normalizing flows Rezende Mohamed».

## Para saber más

### Para saber más

- [Stan User's Guide](https://mc-stan.org/docs/stan-users-guide/index.html) · la guía de modelos de Stan, en inglés
- [PyMC: documentación](https://www.pymc.io/projects/docs/en/stable/learn.html) · cursos y ejemplos de PyMC, en inglés
- [ArviZ](https://python.arviz.org/en/stable/) · diagnósticos y gráficas para cualquier muestreador, en inglés
- [Rank-normalization, folding, and localization: an improved R-hat](https://arxiv.org/abs/1903.08008) · Vehtari, Gelman, Simpson, Carpenter y Bürkner, el R-hat y el ESS de hoy, en inglés
- [The No-U-Turn Sampler](https://jmlr.org/papers/v15/hoffman14a.html) · Hoffman y Gelman, el artículo de NUTS, en inglés
- [A Conceptual Introduction to Hamiltonian Monte Carlo](https://arxiv.org/abs/1701.02434) · Betancourt, la geometría detrás del hamiltoniano, en inglés
- [Variational Inference: A Review for Statisticians](https://arxiv.org/abs/1601.00670) · Blei, Kucukelbir y McAuliffe, en inglés
- [Bayesian Workflow](https://arxiv.org/abs/2011.01808) · Gelman y coautores, el flujo de trabajo completo, en inglés

---

# El modelo lineal gaussiano: del planteamiento clásico al bayesiano

*La autonomía de 30 baterías baja con la temperatura de uso y con los ciclos que ya llevan: mínimos cuadrados da 13,26 − 0,0531 T − 0,1549 c. El proveedor de las celdas dice, por experiencia, que la autonomía baja 0,05 h por grado. Este capítulo junta las dos fuentes con la previa normal-gamma conjugada: la posterior de la pendiente queda en −0,0515 con intervalo creíble (−0,0680; −0,0350), la previa vale lo que unas nueve baterías ficticias, la previa g de Zellner encoge los coeficientes por el factor g/(1 + g) y la predicción de una batería nueva es una t de Student. Al final, cómo se valida todo con simulación y con validación cruzada.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta el [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html) el parámetro era uno solo: la tasa de falla $p$, la media de fallas $\lambda$ o la autonomía media $\mu$. Este capítulo abre la parte de modelos bayesianos con el más usado de todos, la regresión lineal con errores normales. El modelo y su geometría son los de [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html); lo nuevo es poner una previa sobre los coeficientes y la varianza y leer el resultado como una distribución.

**Observación 8.1** (La fábrica). Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio del curso, midió la autonomía de una carga (en horas) de **30 baterías** usadas a distintas temperaturas (de 10,4 a 43,8 °C) y con distintos ciclos previos de carga (de 0 a 7,6 cientos). Es el conjunto `regresion` de `celdas.py`, generado con semilla 2026 a partir de la recta $13{,}2-0{,}045\,T-0{,}18\,c$ con error de desviación $0{,}45$; los datos son ficticios. El proveedor de las celdas, por su parte, publica en su hoja técnica que la autonomía baja **unas 0,05 h por grado** y **unas 0,2 h por cada cien ciclos**.

## El punto de partida clásico: mínimos cuadrados, pruebas t y F y predicción (desarrollado en Modelos lineales)

> **Imagínalo así.** Un taller recibe un auto y debe estimar cuánto rinde el motor. El mecánico nuevo mide treinta recorridos y saca una recta. El mecánico viejo no mide nada, pero ha visto cientos de motores de ese modelo y tiene un número en la cabeza. La estadística clásica escucha solo al nuevo. La bayesiana escucha a los dos y pesa a cada uno según cuánto sabe: si el nuevo midió poco, manda el viejo; si midió mucho, el viejo casi no cuenta.

El **modelo lineal gaussiano** (*Gaussian linear model*) es $y=X\beta+\varepsilon$ con $\varepsilon\sim N(0,\sigma^2I)$, donde $y$ tiene $n$ respuestas, $X$ es la matriz de diseño $n\times p$ de rango $p$ (la primera columna, de unos) y $\beta$ los $p$ coeficientes. En la fábrica, $y_i$ es la autonomía, $x_i=(1,\,T_i,\,c_i)$ y $p=3$.

Lo clásico está en Modelos lineales y aquí solo se recuerda. El estimador de **mínimos cuadrados ordinarios** (*ordinary least squares*, MCO) $b=(X'X)^{-1}X'y$ es la proyección de $y$ sobre el espacio columna de $X$ ([Modelos lineales, cap. 2](https://aaramirez.github.io/mate-modelos-lineales/02-modelo-lineal-como-proyeccion.html)); $s^2=\text{SCE}/(n-p)$ estima $\sigma^2$ sin sesgo, con $\text{SCE}=\|y-Xb\|^2$ la suma de cuadrados del error; cada $(b_j-\beta_j)/(s\sqrt{[(X'X)^{-1}]_{jj}})$ tiene distribución $t_{n-p}$, y la prueba F de la hipótesis lineal general compara modelos anidados ([cap. 5](https://aaramirez.github.io/mate-modelos-lineales/05-hipotesis-lineal-general.html)). La regresión simple, con una sola variable, está en su [cap. 1](https://aaramirez.github.io/mate-modelos-lineales/01-regresion-simple.html).

**Ejemplo 8.2** (la autonomía por mínimos cuadrados). Con las 30 baterías, $b=(13{,}2639;\ -0{,}0531;\ -0{,}1549)$, $\text{SCE}=5{,}6488$, $s=0{,}4574$ y $R^2=0{,}640$. Los errores estándar son $0{,}3128$, $0{,}0101$ y $0{,}0468$, y con $t_{27;\,0{,}975}=2{,}0518$ los intervalos del 95 % son $(12{,}6220;\ 13{,}9058)$, $(-0{,}0738;\ -0{,}0324)$ y $(-0{,}2509;\ -0{,}0589)$. La prueba F de que las dos pendientes son cero da $F=23{,}98$ con 2 y 27 grados de libertad, $p=1{,}0\cdot10^{-6}$. Para una batería nueva a 30 °C con 4 cientos de ciclos, la predicción es $11{,}0514$ h y el intervalo de predicción del 95 %, $(10{,}0952;\ 12{,}0075)$. Si se usa solo la temperatura, la recta es $12{,}8095-0{,}0601\,T$ con $s=0{,}5326$.

*Diagrama: **Las 30 baterías.** Autonomía contra temperatura, con el color según los ciclos previos: las de pocos ciclos quedan arriba. La recta con solo la temperatura y la recta del modelo completo evaluada en 4 cientos de ciclos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-1))

Todo eso responde preguntas sobre procedimientos: qué fracción de los intervalos construidos así cubriría el valor verdadero. La pregunta del ingeniero es otra: dados estos datos y lo que dice el proveedor, ¿qué tan probable es que la autonomía baje más de 0,045 h por grado? Para contestarla hace falta una previa.

## Una variable explicativa con previa normal-gamma conjugada

Con una variable, $x_i=(1,\,T_i)$ y $\beta=(\beta_0,\beta_T)$. Conviene trabajar con la **precisión** $\tau=1/\sigma^2$ (*precision*): las fórmulas suman precisiones, como en la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html).

**Definición 8.3** (previa normal-gamma del modelo lineal). La **previa normal-gamma** (*normal-gamma prior*) $\text{NG}(m_0,V_0,a_0,b_0)$ sobre $(\beta,\tau)$ es

$$
\tau\sim\text{Gamma}(a_0,b_0),\qquad \beta\mid\tau\sim N_p\!\left(m_0,\ \tau^{-1}V_0\right),\tag{8.1}
$$

con $m_0\in\mathbb R^p$, $V_0$ simétrica definida positiva y $a_0,b_0>0$ (forma y tasa). Equivale a que $\sigma^2$ tenga distribución **gamma inversa** $\text{GI}(a_0,b_0)$ (*inverse gamma*, GI), con $E(\sigma^2)=b_0/(a_0-1)$ si $a_0>1$.

La escala de la previa de $\beta$ va multiplicada por $\sigma^2$: si el ruido es grande, la previa sobre los coeficientes también se abre. Ese acoplamiento es lo que la hace conjugada, y también su debilidad, que el [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html) corrige con previas independientes.

**Ejemplo 8.4** (la hoja del proveedor como previa). La hoja dice $13-0{,}05\,T$. Se toma $m_0=(13;\ -0{,}05)$, $V_0=\operatorname{diag}(4;\ 0{,}0016)$, $a_0=3$ y $b_0=0{,}5$. Así $E(\sigma^2)=0{,}25$, una desviación del error cercana a 0,5 h, y con $\sigma^2=0{,}25$ la previa de la pendiente tiene desviación $\sqrt{0{,}25\cdot0{,}0016}=0{,}02$: el proveedor está bastante seguro de que la pendiente anda entre $-0{,}09$ y $-0{,}01$.

El teorema de la sección siguiente, con $p=2$, da la posterior. Con las 30 baterías y solo la temperatura: $a_n=18$, $b_n=4{,}5037$, $E(\sigma^2\mid y)=0{,}2649$; la pendiente tiene posterior $t_{36}$ centrada en $-0{,}0584$ con escala $0{,}0092$ y su intervalo creíble del 95 % es $(-0{,}0771;\ -0{,}0397)$. Mínimos cuadrados daba $-0{,}0601$ con error estándar $0{,}0115$: la posterior se corre un poco hacia el $-0{,}05$ del proveedor y se angosta, porque suma su información.

> **Laboratorio interactivo: Agrega puntos a una nube y mira la banda de rectas muestreadas de la posterior y la banda predictiva**
>
> La gráfica trae autonomía contra temperatura y la recta del proveedor. Un clic o un toque agrega una batería; «Solo 3 baterías» empieza con tres, «Quitar el último punto» deshace. Encima se dibujan 40 rectas sacadas de la posterior (con semilla, que cambia «Otra semilla») y la banda predictiva del 95 % de una batería nueva. Con la previa de referencia hacen falta 3 baterías; con la del proveedor, la banda existe aun sin datos. Agrega una batería muy lejos de la nube y mira cuánto se abren las rectas y la banda.
>
> Haz clic (o toca) dentro de la gráfica para agregar una batería en esa temperatura y esa autonomía. Empieza con 3 y agrega de a una.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-1

## Varias variables explicativas: la posterior de los coeficientes y de la varianza

**Teorema 8.5** (posterior conjugada del modelo lineal). Si $y\mid\beta,\tau\sim N_n(X\beta,\tau^{-1}I)$ y $(\beta,\tau)\sim\text{NG}(m_0,V_0,a_0,b_0)$, entonces $(\beta,\tau)\mid y\sim\text{NG}(m_n,V_n,a_n,b_n)$ con

$$
V_n=\left(V_0^{-1}+X'X\right)^{-1},\qquad m_n=V_n\left(V_0^{-1}m_0+X'y\right),\tag{8.2}
$$

$$
a_n=a_0+\frac n2,\qquad b_n=b_0+\frac12\left(y'y+m_0'V_0^{-1}m_0-m_n'V_n^{-1}m_n\right).\tag{8.3}
$$

La idea: el exponente de la verosimilitud y el de la previa son dos formas cuadráticas en $\beta$; su suma es otra forma cuadrática, y completar el cuadrado la escribe centrada en $m_n$ más un resto que no depende de $\beta$ y que va a parar a la gamma.

**Demostración · [Teorema 8.5](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-post).** La verosimilitud es $p(y\mid\beta,\tau)\propto\tau^{n/2}\exp\{-\frac\tau2(y-X\beta)'(y-X\beta)\}$ y la previa, $\pi(\beta,\tau)\propto\tau^{a_0-1}e^{-b_0\tau}\,\tau^{p/2}\exp\{-\frac\tau2(\beta-m_0)'V_0^{-1}(\beta-m_0)\}$. La posterior es proporcional al producto. Desarrolla la suma de las dos formas cuadráticas:

$$
(y-X\beta)'(y-X\beta)+(\beta-m_0)'V_0^{-1}(\beta-m_0)=\beta'(X'X+V_0^{-1})\beta-2\beta'(X'y+V_0^{-1}m_0)+y'y+m_0'V_0^{-1}m_0.
$$

Con $V_n^{-1}=X'X+V_0^{-1}$ y $m_n=V_n(X'y+V_0^{-1}m_0)$, los dos primeros términos son $\beta'V_n^{-1}\beta-2\beta'V_n^{-1}m_n=(\beta-m_n)'V_n^{-1}(\beta-m_n)-m_n'V_n^{-1}m_n$. Entonces la suma vale $(\beta-m_n)'V_n^{-1}(\beta-m_n)+2(b_n-b_0)$ con $b_n$ de [(8.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-ab), y

$$
\pi(\beta,\tau\mid y)\propto\tau^{a_0+n/2-1}e^{-b_n\tau}\cdot\tau^{p/2}\exp\left\{-\tfrac\tau2(\beta-m_n)'V_n^{-1}(\beta-m_n)\right\}.
$$

El segundo factor es, salvo la constante $(2\pi)^{-p/2}|V_n|^{-1/2}$, que no depende de los parámetros, la densidad $N_p(m_n,\tau^{-1}V_n)$ de $\beta$ dado $\tau$; el primero es el núcleo de $\text{Gamma}(a_n,b_n)$. Falta ver que $b_n>0$: $2(b_n-b_0)$ es el mínimo en $\beta$ de una suma de dos formas cuadráticas no negativas, así que $b_n\ge b_0>0$. $\blacksquare$

∎

Como $X'y=X'Xb$ cuando $X$ tiene rango completo, la media posterior es $m_n=(V_0^{-1}+X'X)^{-1}(V_0^{-1}m_0+X'X\,b)$: un **promedio de la media previa y de mínimos cuadrados ponderado por sus matrices de precisión**, la versión matricial del promedio ponderado del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html).

**Corolario 8.6** (la t de Student de los coeficientes). Integrando $\tau$, $\beta\mid y$ tiene distribución $t$ multivariante con $\nu=2a_n$ grados de libertad, posición $m_n$ y matriz de escala $(b_n/a_n)V_n$. En particular, cada coeficiente cumple $\beta_j\mid y\sim t_{2a_n}\!\left(m_{n,j},\ \sqrt{(b_n/a_n)\,[V_n]_{jj}}\right)$, y $E(\sigma^2\mid y)=b_n/(a_n-1)$.

**Demostración · [Corolario 8.6](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-tmarg).** Sea $Q=(\beta-m_n)'V_n^{-1}(\beta-m_n)$. La densidad marginal de $\beta$ es proporcional a $\int_0^\infty\tau^{a_n+p/2-1}e^{-\tau(b_n+Q/2)}\,d\tau=\Gamma(a_n+p/2)\,(b_n+Q/2)^{-(a_n+p/2)}$, es decir, a $\left(1+\frac{Q}{2b_n}\right)^{-(2a_n+p)/2}$. Con $\nu=2a_n$, $\frac{Q}{2b_n}=\frac1\nu(\beta-m_n)'\left[\tfrac{b_n}{a_n}V_n\right]^{-1}(\beta-m_n)$, y $(1+\frac1\nu(\beta-m)'S^{-1}(\beta-m))^{-(\nu+p)/2}$ es el núcleo de la $t$ multivariante con $\nu$ grados de libertad, posición $m$ y escala $S$. Sus marginales son $t$ univariantes con los mismos $\nu$ y la escala del elemento diagonal (la $t$ multivariante es una normal multivariante dividida por la misma raíz de una ji cuadrada, y las marginales de la normal son normales). La media de $\sigma^2=1/\tau$ con $\tau\sim\text{Gamma}(a_n,b_n)$ es $b_n/(a_n-1)$. $\blacksquare$

∎

**Ejemplo 8.7** (las 30 baterías con la previa del proveedor). Se completa la hoja con los ciclos: $m_0=(13;\ -0{,}05;\ -0{,}20)$, $V_0=\operatorname{diag}(4;\ 0{,}0016;\ 0{,}04)$, $a_0=3$, $b_0=0{,}5$. La marginal previa de $\beta_T$ es $t_6(-0{,}05;\ 0{,}0163)$, con 95 % entre $-0{,}0900$ y $-0{,}0100$. La suma de precisiones solo cambia la diagonal de $X'X$: $V_0^{-1}=\operatorname{diag}(0{,}25;\ 625;\ 25)$ se suma a $X'X$, cuya diagonal es $(30;\ 24\,277{,}33;\ 619{,}97)$. Resulta $a_n=18$, $b_n=3{,}3549$, $E(\sigma^2\mid y)=0{,}1973$ y

$$
m_n=(13{,}2522;\ -0{,}0515;\ -0{,}1631),
$$

con intervalos creíbles del 95 % ($t_{36;\,0{,}975}=2{,}0281$) de $(12{,}7334;\ 13{,}7710)$, $(-0{,}0680;\ -0{,}0350)$ y $(-0{,}2417;\ -0{,}0845)$. ¿Cuánto pesa el proveedor? La información de los datos sobre $\beta_T$, descontado lo que explican los otros coeficientes, es $1/[(X'X)^{-1}]_{TT}=2048$ (en unidades de $\tau$), y la previa aporta 625: como **unas 9 baterías** más. Para los ciclos, 25 contra 95,6: unas 8.

*Diagrama: **La actualización conjugada.** La previa normal-gamma y los datos resumidos en $X'X$, $X'y$, $y'y$ y $n$ entran a la cuenta de [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm) y [(8.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-ab); salen la $t$ de los coeficientes, la gamma de la precisión y la $t$ predictiva.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-2))

*Diagrama: **Previa, verosimilitud y posterior de la pendiente de la temperatura.** La previa del proveedor, ancha; la verosimilitud, centrada en $-0{,}0531$; la posterior, entre las dos y más angosta. La verdad, $-0{,}045$, en discontinua.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-3))

*Diagrama: **Las elipses del 95 % en el plano de las dos pendientes.** La previa, con ejes paralelos; la de los datos, inclinada porque temperatura y ciclos tienen correlación 0,21; la posterior, dentro de ambas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-4))

¿Y si no hay proveedor? La **previa de referencia** (*reference prior*) del modelo lineal es $\pi(\beta,\tau)\propto1/\tau$: plana en $\beta$ y en $\log\sigma$. Es impropia, como las del [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html), y es el límite de la normal-gamma con $V_0^{-1}\to0$, $a_0=-p/2$ y $b_0=0$.

**Proposición 8.8** (con la previa de referencia, la posterior reproduce los números clásicos). Con $\pi(\beta,\tau)\propto1/\tau$ y $n>p$, $\beta\mid y\sim t_{n-p}\!\left(b,\ s^2(X'X)^{-1}\right)$ y $\tau\mid y\sim\text{Gamma}\!\left(\frac{n-p}2,\frac{\text{SCE}}2\right)$. El intervalo creíble de colas iguales de cada $\beta_j$ coincide numéricamente con el intervalo de confianza $t$ clásico.

**Demostración · [Proposición 8.8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ref).** Por la ortogonalidad del residuo de mínimos cuadrados, $\|y-X\beta\|^2=\text{SCE}+(\beta-b)'X'X(\beta-b)$. La posterior es $\pi(\beta,\tau\mid y)\propto\tau^{n/2-1}\exp\{-\frac\tau2[\text{SCE}+(\beta-b)'X'X(\beta-b)]\}$, que es $\text{NG}(b,(X'X)^{-1},\frac{n-p}2,\frac{\text{SCE}}2)$: el factor $\tau^{p/2}$ de la normal de $\beta$ sale de $\tau^{n/2-1}=\tau^{(n-p)/2-1}\tau^{p/2}$. Por el corolario [Corolario 8.6](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-tmarg), $\beta\mid y$ es $t$ con $2a_n=n-p$ grados de libertad y escala $(b_n/a_n)(X'X)^{-1}=\frac{\text{SCE}}{n-p}(X'X)^{-1}=s^2(X'X)^{-1}$. La posterior es propia si $n>p$, porque entonces $a_n>0$. El intervalo de colas iguales es $b_j\pm t_{n-p;\,0{,}975}\,s\sqrt{[(X'X)^{-1}]_{jj}}$, el mismo número que el clásico. $\blacksquare$

∎

La coincidencia es numérica, no de interpretación: el clásico dice que el procedimiento cubre el 95 % de las veces; el bayesiano, que dado lo observado hay probabilidad 0,95 de que $\beta_T$ esté adentro. Con la previa de referencia, $P(\beta_T>0\mid y)=7{,}7\cdot10^{-6}$, exactamente el valor p unilateral de la prueba $t$ de $H_0:\beta_T\ge0$, y $P(\beta_T<-0{,}045\mid y)=0{,}7848$; con la previa del proveedor, $0{,}7853$.

**Observación 8.9** (PyMC en Windows). En Windows sin compilador de C, PyTensor avisa que no encuentra `g++` y usa Python puro: el muestreo es más lento, pero con 4 cadenas de 1000 muestras tarda unos 5 a 10 segundos (más la compilación de la primera vez).

### Práctica (en la terminal): La misma regresión con statsmodels y con PyMC

Vas a ajustar el modelo de las 30 baterías por mínimos cuadrados y por muestreo con previas vagas. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `regresion_bayes.py` en esa carpeta.

```
"""La misma regresión de las 30 baterías con mínimos cuadrados (statsmodels) y con PyMC (previas vagas).

Uso: python regresion_bayes.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymc as pm
import statsmodels.formula.api as smf
from celdas import cargar

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)

d = cargar("regresion")
mco = smf.ols("horas ~ temperatura + ciclos", data=d).fit()
print(mco.params.round(4))
print(mco.conf_int().round(4))
print("s =", round(np.sqrt(mco.scale), 4))

with pm.Model() as modelo:
    b0 = pm.Normal("b0", 0, 100)                 # previas vagas: desviación enorme
    bT = pm.Normal("bT", 0, 100)
    bc = pm.Normal("bc", 0, 100)
    sigma = pm.HalfNormal("sigma", 10)
    mu = b0 + bT * d.temperatura.to_numpy() + bc * d.ciclos.to_numpy()
    pm.Normal("horas", mu, sigma, observed=d.horas.to_numpy())
    t0 = time.time()
    post = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, progressbar=False)
    print(f"muestreo: {time.time() - t0:.0f} s")

print(az.summary(post, ci_prob=0.95, round_to=4))
bT_s = post.posterior["bT"].to_numpy().ravel()
print("P(bT < -0,045 | y) =", round((bT_s < -0.045).mean(), 3))

# banda de rectas: autonomía contra temperatura con 4 cientos de ciclos
T = np.linspace(10, 45, 50)
s = az.extract(post, num_samples=200, random_seed=2026)
for b0_, bT_, bc_ in zip(s["b0"].values, s["bT"].values, s["bc"].values):
    plt.plot(T, b0_ + bT_ * T + bc_ * 4, color="tab:green", alpha=0.05)
plt.plot(T, mco.params["Intercept"] + mco.params["temperatura"] * T + mco.params["ciclos"] * 4, "k--",
         label="mínimos cuadrados")
plt.scatter(d.temperatura, d.horas, s=15, color="black")
plt.xlabel("temperatura (°C)")
plt.ylabel("autonomía (h), con 4 cientos de ciclos")
plt.legend()
plt.savefig("regresion_bayes.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python regresion_bayes.py
```

**Qué observar:** statsmodels da $(13{,}2639;\ -0{,}0531;\ -0{,}1549)$ y los intervalos $(-0{,}0738;\ -0{,}0324)$ y $(-0{,}2509;\ -0{,}0589)$ para las pendientes. PyMC da medias posteriores $13{,}2678$, $-0{,}0529$ y $-0{,}1569$, iguales a mínimos cuadrados salvo el error de Monte Carlo (la columna `mcse_mean`, de 0,0003 para $\beta_T$), y R-hat de 1,0023 o menos. Los intervalos de colas iguales (`eti95`) son $(-0{,}0733;\ -0{,}0314)$ y $(-0{,}2534;\ -0{,}0579)$: casi los clásicos, pero no idénticos, porque las previas de PyMC no son exactamente $1/\tau$ y porque salen de 4000 muestras. La media posterior de $\sigma$, $0{,}4804$, supera a $s=0{,}4574$: la posterior de $\sigma$ tiene cola a la derecha. $P(\beta_T<-0{,}045\mid y)$ sale $0{,}774$, cerca del $0{,}7848$ exacto.

## La previa g de Zellner

Elegir $V_0$ en varias dimensiones es difícil: hay que decir cuánto se cree en cada coeficiente y cómo se correlacionan. Arnold Zellner propuso en 1986 una salida que solo pide un número.

**Definición 8.10** (previa g de Zellner). Sean $Z$ la matriz $n\times k$ de covariables **centradas** (cada columna menos su media) y el modelo $y=\alpha\mathbf 1+Z\beta+\varepsilon$. La **previa g** (*g-prior*) es

$$
\beta\mid\sigma^2\sim N_k\!\left(0,\ g\,\sigma^2(Z'Z)^{-1}\right),\qquad \pi(\alpha,\sigma^2)\propto1/\sigma^2,\tag{8.4}
$$

con $g>0$ fijo. Se escribe $\text{SCT}=\sum(y_i-\bar y)^2$ para la suma de cuadrados total (*total sum of squares*, SCT).

La matriz de la previa es la de la verosimilitud multiplicada por $g$: la previa tiene la forma de la información de los datos y vale $1/g$ de ella. Con $g=n$, la **previa de información unitaria** (*unit information prior*; Kass y Wasserman, 1995), la previa vale lo que una sola observación. Centrar las covariables hace que $\alpha$ y $\beta$ se separen: $\alpha\mid\sigma^2,y\sim N(\bar y,\sigma^2/n)$, independiente de $\beta$.

**Proposición 8.11** (el factor de contracción g/(1+g)). Con la previa g, si $b=(Z'Z)^{-1}Z'y$ es el estimador de mínimos cuadrados de las pendientes y $R^2$ el coeficiente de determinación,

$$
\begin{aligned}
\beta\mid\sigma^2,y&\sim N_k\!\left(\frac{g}{1+g}\,b,\ \frac{g}{1+g}\,\sigma^2(Z'Z)^{-1}\right),\\
\sigma^2\mid y&\sim\text{GI}\!\left(\frac{n-1}2,\ \frac{\text{SCT}}2\Bigl(1-\frac{g}{1+g}R^2\Bigr)\right),
\end{aligned}\tag{8.5}
$$

con SCT la suma de cuadrados total. La media posterior de las pendientes es la de mínimos cuadrados encogida hacia cero por $g/(1+g)$.

**Demostración · [Proposición 8.11](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-gcontr).** Como $Z'\mathbf 1=0$, $\|y-\alpha\mathbf 1-Z\beta\|^2=n(\bar y-\alpha)^2+\|y_c-Z\beta\|^2$ con $y_c=y-\bar y\mathbf 1$, y la integral en $\alpha$ deja un factor $\sigma\sqrt{2\pi/n}$. En $\beta$, dado $\sigma^2$, se multiplican $\exp\{-\frac1{2\sigma^2}\|y_c-Z\beta\|^2\}$ y $\exp\{-\frac1{2g\sigma^2}\beta'Z'Z\beta\}$. Es el [Teorema 8.5](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-post) con $V_0=g(Z'Z)^{-1}$ y $m_0=0$: $V_n^{-1}=Z'Z/g+Z'Z=\frac{1+g}{g}Z'Z$, así que $V_n=\frac g{1+g}(Z'Z)^{-1}$ y $m_n=V_nZ'y_c=\frac g{1+g}(Z'Z)^{-1}Z'y=\frac g{1+g}b$. El resto del exponente es $y_c'y_c-m_n'V_n^{-1}m_n=\text{SCT}-\frac g{1+g}b'Z'Zb$, y $b'Z'Zb=R^2\,\text{SCT}$ es la suma de cuadrados explicada. Las potencias de $\sigma^2$: $-\frac n2$ de la verosimilitud, $+\frac12$ de la integral de $\alpha$, $-\frac k2$ de la previa de $\beta$, $-1$ de $\pi(\sigma^2)$ y $+\frac k2$ al integrar $\beta$; suman $-\frac{n-1}2-1$, el exponente de una $\text{GI}(\frac{n-1}2,\cdot)$. $\blacksquare$

∎

**Ejemplo 8.12** (la previa g con las baterías). Con covariables centradas, las pendientes de mínimos cuadrados son las mismas, $-0{,}0531$ y $-0{,}1549$. Con $g=n=30$ el factor es $30/31=0{,}9677$ y las medias posteriores son $-0{,}0514$ y $-0{,}1499$; con $g=1$, la mitad: $-0{,}0265$ y $-0{,}0775$; con $g=1000$, prácticamente mínimos cuadrados. Con $g=30$, $E(\sigma^2\mid y)=\text{SCT}(1-0{,}9677\cdot0{,}6398)/27=0{,}2212$, con $\text{SCT}=15{,}6827$.

La previa g tiene otra virtud: su verosimilitud marginal sale en forma cerrada, y con ella los factores de Bayes del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) entre submodelos.

**Proposición 8.13** (factor de Bayes con la previa g). Sea $M_\gamma$ el modelo con $k_\gamma$ de las covariables y coeficiente de determinación $R^2_\gamma$, y $M_0$ el modelo con solo el intercepto, todos con $\pi(\alpha,\sigma^2)\propto1/\sigma^2$. Entonces

$$
B_{\gamma0}=\frac{m_\gamma(y)}{m_0(y)}=(1+g)^{(n-1-k_\gamma)/2}\,\bigl[1+g(1-R^2_\gamma)\bigr]^{-(n-1)/2}.\tag{8.6}
$$

**Demostración · [Proposición 8.13](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-gbf).** Dado $\sigma^2$, e integrado $\beta$, el vector centrado $y_c$ es normal con media 0 y covarianza $\sigma^2(I+gP)$ en el espacio de dimensión $n-1$ ortogonal a $\mathbf 1$, donde $P=Z_\gamma(Z_\gamma'Z_\gamma)^{-1}Z_\gamma'$ es el proyector sobre las covariables. $P$ tiene $k_\gamma$ autovalores 1 y el resto 0, así que $\det(I+gP)=(1+g)^{k_\gamma}$ y $(I+gP)^{-1}=I-\frac g{1+g}P$, con lo que $y_c'(I+gP)^{-1}y_c=\text{SCT}(1-\frac g{1+g}R^2_\gamma)$. Integrar $\sigma^2$ con $1/\sigma^2$ da

$$
m_\gamma(y)=K\,(1+g)^{-k_\gamma/2}\Bigl[\text{SCT}\Bigl(1-\tfrac g{1+g}R^2_\gamma\Bigr)\Bigr]^{-(n-1)/2},
$$

con la misma constante $K$ en todos los modelos, porque $\alpha$ y $\sigma^2$ son comunes y tienen la misma previa (por eso la previa impropia no estorba). El modelo nulo es el caso $k=0$, $R^2=0$. Dividiendo, $(1+g)^{-k_\gamma/2}(1-\frac g{1+g}R^2_\gamma)^{-(n-1)/2}=(1+g)^{-k_\gamma/2}\bigl(\frac{1+g(1-R_\gamma^2)}{1+g}\bigr)^{-(n-1)/2}$, que es [(8.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-gbf). $\blacksquare$

∎

Con $g=30$: el modelo con solo la temperatura ($R^2=0{,}4935$) tiene $B=2204$ contra el nulo; solo ciclos ($R^2=0{,}2717$), $15$; los dos, $38\,725$. Con los cuatro modelos igual de probables antes, las probabilidades posteriores son $2{,}4\cdot10^{-5}$, $0{,}0538$, $0{,}0004$ y $0{,}9458$, y el factor de Bayes de «temperatura y ciclos» contra «solo temperatura» es $17{,}6$. Si $g$ es fijo, sin embargo, la previa g tiene problemas conocidos cuando $R^2$ se acerca a 1; las mezclas sobre $g$ (Liang y otros, 2008) los evitan.

*Diagrama: **La previa g encoge.** Las dos pendientes posteriores contra $g$ en escala logarítmica: de 0 a mínimos cuadrados, con el factor $g/(1+g)$ abajo y $g=n=30$ marcado.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-6))

> **Laboratorio interactivo: Mueve g en la previa de Zellner y mira los coeficientes ir de cero a mínimos cuadrados**
>
> Mueve $\log_{10}g$ de $-1$ a 4. La primera gráfica dibuja las dos pendientes posteriores contra $\log g$ con el punto actual; la segunda, la recta posterior en 4 cientos de ciclos contra la de mínimos cuadrados. La lectura da el factor $g/(1+g)$, las pendientes, $E(\sigma^2\mid y)$, los factores de Bayes de [(8.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-gbf) y la probabilidad de los cuatro modelos. Busca el $g$ desde el cual «solo temperatura» deja de ser el favorito.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-2

### La previa como datos ficticios

La previa g se puede leer como datos: $\beta\sim N(0,g\sigma^2(Z'Z)^{-1})$ es lo que diría la posterior de un experimento ficticio con el mismo diseño $Z$, respuestas iguales a la media y cada observación con peso $1/g$; es decir, $n/g$ observaciones ficticias. La idea vale para cualquier previa conjugada.

**Proposición 8.14** (la previa conjugada son datos ficticios). Sean $X_0$ ($n_0\times p$) e $y_0$ tales que $X_0'X_0=V_0^{-1}$ y $X_0'y_0=V_0^{-1}m_0$; existen siempre, por ejemplo con $X_0=L'$ e $y_0=L'm_0$, donde $V_0^{-1}=LL'$ es la factorización de Cholesky. Entonces la media posterior $m_n$ es el estimador de mínimos cuadrados con los datos aumentados $\binom{X}{X_0}$ y $\binom{y}{y_0}$.

**Demostración · [Proposición 8.14](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ficticios).** Mínimos cuadrados con los datos aumentados es $(X'X+X_0'X_0)^{-1}(X'y+X_0'y_0)=(X'X+V_0^{-1})^{-1}(X'y+V_0^{-1}m_0)=m_n$ por [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm). Con $X_0=L'$, $X_0'X_0=LL'=V_0^{-1}$ y $X_0'y_0=LL'm_0=V_0^{-1}m_0$. $\blacksquare$

∎

Con una variable, la hoja del proveedor se puede poner como $k$ baterías ficticias a 15 °C con 12,25 h y $k$ a 40 °C con 11 h, sobre la recta $13-0{,}05\,T$. Con $k=3$, $V_0^{-1}=3X_0'X_0=\begin{pmatrix}6&165\\165&5475\end{pmatrix}$, $m_0=(13;\ -0{,}05)$ y la media posterior es $12{,}7968-0{,}0568\,T$: entre la recta del proveedor y la de mínimos cuadrados, $12{,}8095-0{,}0601\,T$. La parte de la varianza también es ficticia: $\text{Gamma}(a_0,b_0)$ equivale a $2a_0$ observaciones que aportan una suma de cuadrados $2b_0$.

*Diagrama: **Seis baterías ficticias.** Las 30 reales, tres ficticias a 15 °C y tres a 40 °C sobre la recta del proveedor, la recta de mínimos cuadrados de las reales y la de todas juntas, que es la media posterior.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-5))

> **Laboratorio interactivo: La previa como datos ficticios: mira la previa conjugada dibujada como puntos extra en la nube y cómo tiran de la recta al cambiar su peso**
>
> Mueve $k$, el número de baterías ficticias en cada uno de los dos puntos (de 0 a 40), y la altura de la recta del proveedor a 15 y a 40 °C. El tamaño de los círculos naranjas crece con $k$. La recta verde es mínimos cuadrados con los ficticios, que es la media posterior. La lectura traduce los ficticios a $m_0$ y $V_0^{-1}$. Con «Un proveedor optimista» (15 baterías por punto en una recta alta), mira cuánto arrastra la previa a la recta, y luego baja $k$.
>
> Las ficticias caen sobre la recta del proveedor: no agregan suma de cuadrados. La parte de la varianza de la previa (a₀, b₀) son otras 2a₀ observaciones ficticias que solo aportan su suma de cuadrados 2b₀.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-3

## Predicción bayesiana: la predictiva posterior es una t de Student

Para predecir la autonomía de una batería nueva solo hacen falta $m_n$, $V_n$, $a_n$ y $b_n$. Antes de deducir la predictiva, la cuenta completa, paso a paso.

> **Laboratorio interactivo: Calculadora paso a paso: la precisión de la previa y X'X se suman, y cada matriz intermedia se muestra hasta llegar a la media posterior de los coeficientes**
>
> Con las 30 baterías y la previa del proveedor (o una vaga), «Siguiente paso» muestra en orden $V_0^{-1}$, $X'X$, su suma, la inversa $V_n$ por Gauss-Jordan, $V_0^{-1}m_0+X'y$, $m_n$ y, al final, $a_n$, $b_n$ y el intervalo de $\beta_T$. La matriz nueva sale con borde azul. El deslizador multiplica la precisión de la previa por $c$, de 0,01 a 100: mira cómo la diagonal de $V_n^{-1}$ casi no cambia hasta que $c\,V_0^{-1}$ se acerca a $X'X$, y cómo la gráfica de intervalos lleva la posterior de mínimos cuadrados a la previa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-4

**Teorema 8.15** (la predictiva posterior del modelo lineal). Para una batería nueva con regresores $\tilde x$ y respuesta $\tilde y=\tilde x'\beta+\tilde\varepsilon$, $\tilde\varepsilon\sim N(0,\tau^{-1})$ independiente de $y$, la predictiva posterior es

$$
\tilde y\mid y\sim t_{2a_n}\!\left(\tilde x'm_n,\ \sqrt{\tfrac{b_n}{a_n}\bigl(1+\tilde x'V_n\tilde x\bigr)}\right).\tag{8.7}
$$

La idea: dado $\tau$, $\tilde y$ es suma de dos normales independientes, la incertidumbre del coeficiente y el ruido nuevo; al promediar sobre la gamma de $\tau$, la normal se vuelve $t$.

**Demostración · [Teorema 8.15](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-pred).** Dado $\tau$ y $y$, $\tilde x'\beta\sim N(\tilde x'm_n,\tau^{-1}\tilde x'V_n\tilde x)$ por el [Teorema 8.5](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-post), y $\tilde\varepsilon\sim N(0,\tau^{-1})$ es independiente de $\beta$. Su suma es $\tilde y\mid\tau,y\sim N(\tilde x'm_n,\tau^{-1}h)$ con $h=1+\tilde x'V_n\tilde x$. Entonces

$$
p(\tilde y\mid y)=\int_0^\infty\sqrt{\tfrac{\tau}{2\pi h}}\,e^{-\tau(\tilde y-\tilde x'm_n)^2/(2h)}\,\frac{b_n^{a_n}}{\Gamma(a_n)}\tau^{a_n-1}e^{-b_n\tau}\,d\tau\propto\Bigl(b_n+\frac{(\tilde y-\tilde x'm_n)^2}{2h}\Bigr)^{-(a_n+1/2)}.
$$

Con $\nu=2a_n$ y $s^2=b_nh/a_n$, el último paréntesis es proporcional a $\bigl(1+\frac1\nu\frac{(\tilde y-\tilde x'm_n)^2}{s^2}\bigr)^{-(\nu+1)/2}$, el núcleo de $t_\nu(\tilde x'm_n,s)$. $\blacksquare$

∎

La escala tiene dos sumandos: $\frac{b_n}{a_n}\tilde x'V_n\tilde x$, lo que no se sabe de la recta, que se achica al crecer $n$; y $\frac{b_n}{a_n}$, el ruido de la batería nueva, que no se achica nunca. Lejos del centro de los datos, $\tilde x'V_n\tilde x$ crece y la banda se abre como una trompeta.

**Ejemplo 8.16** (una batería a 30 °C con 4 cientos de ciclos). Con $\tilde x=(1;\ 30;\ 4)$ y la previa del proveedor, $\tilde y\mid y\sim t_{36}(11{,}0551;\ 0{,}4396)$ y el intervalo predictivo del 95 % es $(10{,}1636;\ 11{,}9467)$. Con la previa de referencia, $t_{27}(11{,}0514;\ 0{,}4660)$ e intervalo $(10{,}0952;\ 12{,}0075)$: el intervalo de predicción clásico, número por número. El atajo de «enchufar» $b$ y $s$ en una normal, $11{,}0514\pm1{,}96\cdot0{,}4574=(10{,}1549;\ 11{,}9479)$, es más angosto que el de referencia porque ignora la incertidumbre de los coeficientes y de $\sigma$. La media de las baterías así, no una sola, va de $10{,}8685$ a $11{,}2343$.

*Diagrama: **La banda de la media y la banda predictiva.** Con la previa de referencia y 4 cientos de ciclos: la banda angosta de $\tilde x'\beta$, que se abre en los extremos, y la ancha de $\tilde y$, la $t_{27}$, que no baja del ruido.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-7))

## Selección y validación del modelo por simulación y remuestreo

Un modelo bayesiano se revisa con dos preguntas distintas: ¿el código calcula bien la posterior que dice calcular?, y ¿el modelo predice bien datos que no vio? La primera se contesta simulando; la segunda, dejando datos afuera.

**Validación por simulación.** Si se saca $\tilde\theta$ de la previa, se simulan datos $\tilde y$ con él y se calcula la posterior, el $\tilde\theta$ verdadero debe parecer una muestra más de esa posterior. Cook, Gelman y Rubin (2006) lo usaron para encontrar errores de programación, y Talts y otros (2018) lo convirtieron en la **calibración basada en simulación** (*simulation-based calibration*, SBC).

**Proposición 8.17** (el rango del parámetro verdadero es uniforme). Sean $\tilde\theta\sim\pi$, $\tilde y\mid\tilde\theta\sim p(y\mid\tilde\theta)$ y, dado $\tilde y$, $\theta^{(1)},\dots,\theta^{(L)}$ independientes de $\pi(\theta\mid\tilde y)$, con $\theta$ real y distribución continua. Entonces el rango $r=\#\{l:\theta^{(l)}<\tilde\theta\}$ es uniforme en $\{0,1,\dots,L\}$.

**Demostración · [Proposición 8.17](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-sbc).** La densidad conjunta de $(\tilde\theta,\theta^{(1)},\dots,\theta^{(L)})$ es $\int\pi(\tilde\theta)p(\tilde y\mid\tilde\theta)\prod_l\pi(\theta^{(l)}\mid\tilde y)\,d\tilde y$. Por el teorema de Bayes, $\pi(\tilde\theta)p(\tilde y\mid\tilde\theta)=m(\tilde y)\pi(\tilde\theta\mid\tilde y)$, así que la conjunta es $\int m(\tilde y)\,\pi(\tilde\theta\mid\tilde y)\prod_l\pi(\theta^{(l)}\mid\tilde y)\,d\tilde y$, simétrica en sus $L+1$ argumentos: los $L+1$ valores son intercambiables. Como no hay empates (con probabilidad 1), cada uno de ellos tiene la misma probabilidad, $1/(L+1)$, de ser el $(r+1)$-ésimo menor, para cada $r$. $\blacksquare$

∎

Con la previa del proveedor, 1000 repeticiones (semilla 2026) y $L=99$, los rangos de $\beta_T$ agrupados en diez casillas dan 100, 93, 100, 113, 96, 98, 108, 89, 97 y 106: la prueba ji cuadrada de uniformidad da $\chi^2=4{,}68$ con $p=0{,}86$. Si se introduce a propósito un error, ajustar con una previa diez veces más angosta que la de la simulación, las casillas extremas reciben 271 y 314: la posterior calculada es demasiado angosta y el valor verdadero cae seguido fuera de ella. En las mismas 1000 simulaciones, el intervalo del 95 % cubrió el $\beta_T$ verdadero 954 veces. Esa es una cobertura **promediada sobre la previa**; en el valor verdadero fijo $(13{,}2;\ -0{,}045;\ -0{,}18)$ con $\sigma=0{,}45$, 1000 conjuntos simulados dan 0,967 con la previa del proveedor y 0,946 con la de referencia.

*Diagrama: **La calibración basada en simulación.** El ciclo previa → datos → posterior → 99 muestras → rango, repetido mil veces; abajo, el histograma plano de un código correcto y el de un código con la previa equivocada, con forma de U.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-9))

**Validación por remuestreo.** Para comparar modelos por cómo predicen, se deja fuera cada batería, se ajusta con las otras 29 y se evalúa la densidad predictiva [(8.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-pred) en la batería que faltó. La suma de los logaritmos es la **densidad predictiva logarítmica esperada dejando uno fuera** (*expected log predictive density, leave-one-out*, elpd LOO), que el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) aproxima con muestras; aquí, con previas conjugadas, sale exacta. Con la previa de referencia: modelo nulo $-34{,}91$, solo temperatura $-25{,}91$, solo ciclos $-31{,}22$ y temperatura y ciclos $-22{,}04$. El factor de Bayes y la validación cruzada eligen lo mismo, aunque miden cosas distintas: el primero, qué tan bien predijo cada modelo los datos uno tras otro desde la previa; la segunda, qué tan bien predice cada dato desde los demás. El *bootstrap* de [Inferencia, cap. 12](https://aaramirez.github.io/mate-inferencia/12-remuestreo.html) y la validación en $K$ bloques son las otras formas de remuestrear.

*Diagrama: **Dos criterios, el mismo ganador.** La probabilidad posterior de los cuatro modelos con la previa g y el elpd LOO exacto: los dos prefieren temperatura y ciclos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-8))

> **Laboratorio interactivo: Lado a lado: mínimos cuadrados y posterior con previa informativa para n = 5 y para n = 500**
>
> El laboratorio simula, con semilla, baterías de la recta verdadera $13{,}2-0{,}045\,T-0{,}18\,c$ con $\sigma=0{,}45$: un conjunto chico ($n$ de 4 a 20, 5 al empezar) y uno de 500. Para cada uno dibuja tres intervalos del 95 % de $\beta_T$: la previa, mínimos cuadrados y la posterior, con la verdad en discontinua. Cambia la semilla varias veces con $n=5$ y mira cuánto salta mínimos cuadrados y cuánto la posterior. Luego elige la previa equivocada, centrada en $-0{,}10$: con $n=5$ engaña, con $n=500$ casi no importa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-lab-5

*Diagrama: **El flujo de trabajo bayesiano de una regresión.** Modelo, previa, comprobación predictiva previa, ajuste, diagnóstico, comprobación predictiva posterior y validación, decisión; con los regresos a la previa o al modelo cuando algo falla.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#08-diagrama-10))

> **En la práctica.** **Regresión bayesiana en producción.** En Python, PyMC y Bambi (que escribe `bmb.Model("horas ~ temperatura + ciclos", d)` con fórmulas como las de R) ajustan este modelo con previas a elección; en R, `brms` y `rstanarm` lo hacen sobre Stan. `BayesianRidge` de scikit-learn es la regresión con previa normal sobre los coeficientes y gamma sobre las precisiones, cuyos hiperparámetros se eligen maximizando la evidencia. La actualización conjugada de [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm) es la base de los **mínimos cuadrados recursivos**, que agregan una observación a la vez sin invertir matrices grandes: así ajustan en línea su modelo los sistemas de gestión de baterías (BMS, *battery management system*) que estiman la resistencia interna y la capacidad a medida que la batería envejece, un caso particular del filtro de Kalman del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html). La previa g y sus mezclas están en el paquete `BAS` de R para seleccionar variables, y la calibración basada en simulación, en el paquete `SBC` de R y en los flujos de trabajo de Stan.

## Ejercicios

**Ejercicio 8.1** ★☆☆. Con la previa de referencia, $b_T=-0{,}0531$, error estándar $0{,}0101$ y $n-p=27$. Escribe la posterior de $\beta_T$ y su intervalo creíble del 95 %.

**Pista.** Usa la [Proposición 8.8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ref) y $t_{27;\,0{,}975}=2{,}0518$.

**Solución.** $\beta_T\mid y\sim t_{27}(-0{,}0531;\ 0{,}0101)$; el intervalo es $-0{,}0531\pm2{,}0518\cdot0{,}0101=(-0{,}0738;\ -0{,}0324)$, el mismo que el de confianza.

**Ejercicio 8.2** ★☆☆. Con la previa g, ¿qué factor de contracción corresponde a $g=1$, $g=9$ y $g=n=30$? ¿Cuál es la media posterior de $\beta_c$ en cada caso, si mínimos cuadrados da $-0{,}1549$?

**Pista.** El factor es $g/(1+g)$.

**Solución.** $0{,}5$, $0{,}9$ y $0{,}9677$; las medias, $-0{,}0775$, $-0{,}1394$ y $-0{,}1499$.

**Ejercicio 8.3** ★☆☆. Con la previa de referencia, la predicción a 45 °C y 8 cientos de ciclos es $9{,}6352$ con escala predictiva $0{,}5171$. Calcula el intervalo predictivo del 95 %.

**Pista.** Es una $t_{27}$: multiplica la escala por $2{,}0518$.

**Solución.** $9{,}6352\pm2{,}0518\cdot0{,}5171=9{,}6352\pm1{,}0610=(8{,}5742;\ 10{,}6962)$. Es más ancho que el de 30 °C y 4 cientos, $(10{,}0952;\ 12{,}0075)$, porque el punto está en la esquina de los datos.

**Ejercicio 8.4** ★★☆. Con una sola variable sin intercepto, $y_i=\beta x_i+\varepsilon_i$, y previa $\beta\mid\tau\sim N(m_0,\tau^{-1}v_0)$, demuestra que $m_n$ es un promedio ponderado de $m_0$ y de $b=\sum x_iy_i/\sum x_i^2$, y di los pesos.

**Pista.** Especializa [(8.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-vm) con $p=1$.

**Solución.** $V_n=1/(1/v_0+\sum x_i^2)$ y $m_n=V_n(m_0/v_0+\sum x_iy_i)=V_n(m_0/v_0+b\sum x_i^2)$. Los pesos son $w_0=(1/v_0)/(1/v_0+\sum x_i^2)$ para $m_0$ y $1-w_0$ para $b$: las precisiones relativas de la previa y de los datos.

**Ejercicio 8.5** ★★☆. Ponle a la hoja del proveedor, con una variable, $k=3$ baterías ficticias a 15 °C (12,25 h) y 3 a 40 °C (11 h). Calcula $V_0^{-1}=X_0'X_0$ y verifica que $V_0^{-1}m_0=X_0'y_0$ da $m_0=(13;\ -0{,}05)$.

**Pista.** $X_0$ tiene tres filas $(1;\ 15)$ y tres $(1;\ 40)$.

**Solución.** $X_0'X_0=\begin{pmatrix}6&165\\165&3(225)+3(1600)\end{pmatrix}=\begin{pmatrix}6&165\\165&5475\end{pmatrix}$ y $X_0'y_0=(3\cdot12{,}25+3\cdot11;\ 3\cdot15\cdot12{,}25+3\cdot40\cdot11)=(69{,}75;\ 1871{,}25)$. Resolviendo, $6m_1+165m_2=69{,}75$ y $165m_1+5475m_2=1871{,}25$ dan $m_2=-0{,}05$ y $m_1=13$.

**Ejercicio 8.6** ★★☆. Demuestra que, con la previa de referencia, $P(\beta_j>0\mid y)$ es igual al valor p de la prueba $t$ unilateral de $H_0:\beta_j\ge0$ contra $H_1:\beta_j<0$. Compruébalo con $\beta_T$, cuyo estadístico es $t=-5{,}2526$ con 27 grados de libertad.

**Pista.** $P(\beta_j>0\mid y)=P\bigl(T_{27}>-b_j/\text{ee}_j\bigr)$ con $T_{27}$ una $t$ estándar, y la $t$ es simétrica.

**Solución.** $P(\beta_j>0\mid y)=P(b_j+\text{ee}_jT>0)=P(T>-b_j/\text{ee}_j)=P(T<b_j/\text{ee}_j)$, que es el valor p unilateral izquierdo con $t=b_j/\text{ee}_j$. Con $t=-5{,}2526$, $P(T_{27}<-5{,}2526)=7{,}7\cdot10^{-6}$.

**Ejercicio 8.7** ★★★. Con la previa g, deduce $E(\sigma^2\mid y)=\text{SCT}\bigl(1-\frac g{1+g}R^2\bigr)/(n-3)$ y calcúlala con $g=30$, $\text{SCT}=15{,}6827$, $R^2=0{,}6398$ y $n=30$.

**Pista.** La media de $\text{GI}(\alpha,\beta)$ es $\beta/(\alpha-1)$; usa [(8.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-gpost).

**Solución.** Con $\alpha=(n-1)/2$ y $\beta=\frac{\text{SCT}}2(1-\frac g{1+g}R^2)$, $E(\sigma^2\mid y)=\frac{\text{SCT}(1-\frac g{1+g}R^2)/2}{(n-1)/2-1}=\frac{\text{SCT}(1-\frac g{1+g}R^2)}{n-3}$. Numéricamente, $15{,}6827(1-0{,}9677\cdot0{,}6398)/27=15{,}6827\cdot0{,}3809/27=0{,}2212$.

**Ejercicio 8.8** ★★★. Demuestra que, con la previa de referencia, el intervalo predictivo del 95 % de [(8.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-pred) coincide con el intervalo de predicción clásico $\tilde x'b\pm t_{n-p;\,0{,}975}\,s\sqrt{1+\tilde x'(X'X)^{-1}\tilde x}$.

**Pista.** En la [Proposición 8.8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#bay08-ref), $m_n=b$, $V_n=(X'X)^{-1}$, $a_n=(n-p)/2$ y $b_n=\text{SCE}/2$.

**Solución.** $2a_n=n-p$ y $\frac{b_n}{a_n}=\frac{\text{SCE}}{n-p}=s^2$, así que [(8.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html#eq:bay08-pred) es $t_{n-p}\bigl(\tilde x'b,\ s\sqrt{1+\tilde x'(X'X)^{-1}\tilde x}\bigr)$; sus cuantiles 2,5 % y 97,5 % son los extremos del intervalo clásico.

**Ejercicio 8.9** ★★★. En la calibración basada en simulación, explica qué forma tendría el histograma de rangos si la posterior calculada estuviera **corrida** hacia valores altos de $\beta_T$ (por ejemplo, por un signo mal puesto en $m_0$), y por qué.

**Pista.** Si la posterior calculada está a la derecha de la correcta, ¿cuántas de las 99 muestras quedan por debajo del valor verdadero?

**Solución.** Pocas: el rango $r=\#\{\theta^{(l)}<\tilde\theta\}$ sale chico con frecuencia y el histograma se amontona a la izquierda (decreciente). Una posterior demasiado angosta da forma de U; una demasiado ancha, forma de joroba en el centro; una corrida, una pendiente.

## Con la IA

### Prompt para la IA: Mi previa en datos ficticios

```
Te voy a dar mi previa normal-gamma para una regresión ($m_0$, $V_0$, $a_0$, $b_0$) y el tamaño de mi muestra. Tradúcela a datos ficticios: cuántas observaciones equivalentes aporta para cada coeficiente, en qué puntos del diseño quedarían y cuánta suma de cuadrados agrega a la varianza. Dime si mi previa pesa más que los datos en algún coeficiente.
```

### Prompt para la IA: Revisa mi deducción de la predictiva t

```
Te paso mi deducción de que la predictiva posterior del modelo lineal conjugado es una t con $2a_n$ grados de libertad y escala $\sqrt{(b_n/a_n)(1+\tilde x'V_n\tilde x)}$. Revisa la parte en que integro la precisión y señálame el primer error sin escribir la deducción completa.
```

## La idea clave

El modelo lineal con previa normal-gamma es conjugado: la posterior suma las precisiones de la previa y de los datos, $V_n^{-1}=V_0^{-1}+X'X$, y su media es un promedio de la previa y de mínimos cuadrados ponderado por esas precisiones. Al integrar la varianza, los coeficientes y la predicción de una batería nueva son $t$ de Student. Con la previa de referencia, los números son los clásicos; con la del proveedor, la pendiente pasa de $-0{,}0531$ a $-0{,}0515$ y el intervalo se angosta, porque la hoja técnica vale como nueve baterías. La previa g pide un solo número y encoge por $g/(1+g)$; da factores de Bayes cerrados, que eligen temperatura y ciclos, igual que la validación cruzada. La calibración por simulación comprueba que el cálculo es correcto. **Con previas conjugadas, la regresión bayesiana es mínimos cuadrados con datos ficticios añadidos por la previa.**

## Pruébate

### Pruébate

- **¿Por qué se trabaja con la precisión $\tau=1/\sigma^2$?**
  Respuesta: Porque las precisiones se suman: $V_n^{-1}=V_0^{-1}+X'X$, y la gamma sobre $\tau$ es conjugada.
- **¿Qué distribución tiene un coeficiente después de integrar la varianza?**
  Respuesta: Una $t$ con $2a_n$ grados de libertad, posición $m_{n,j}$ y escala $\sqrt{(b_n/a_n)[V_n]_{jj}}$.
- **¿Con qué previa coinciden los intervalos creíbles con los de confianza clásicos?**
  Respuesta: Con la de referencia, $\pi(\beta,\tau)\propto1/\tau$.
- **¿Qué hace el factor $g/(1+g)$?**
  Respuesta: Encoge hacia cero las pendientes de mínimos cuadrados; con $g=n$, la previa vale una observación.
- **¿Por qué la banda predictiva no se angosta hasta cero aunque $n$ crezca?**
  Respuesta: Porque incluye el ruido de la batería nueva, $b_n/a_n$, que estima $\sigma^2$ y no baja con $n$.
- **¿Qué forma tiene el histograma de la calibración basada en simulación si todo está bien?**
  Respuesta: Plano: el rango del parámetro verdadero es uniforme.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la «paradoja de la información» de la previa g con $g$ fijo y por qué la evitan las mezclas de previas g?
   Pista: busca «information paradox g-prior Liang Paulo Molina Clyde Berger».
2. ¿Qué es el *bootstrap* bayesiano de Rubin y en qué se diferencia del de Efron?
   Pista: busca «Bayesian bootstrap Rubin 1981 Dirichlet weights».
3. ¿Cómo se extiende la normal-gamma a una regresión con varias respuestas a la vez?
   Pista: busca «matrix normal inverse Wishart multivariate regression conjugate».
4. ¿Qué es un factor de olvido en los mínimos cuadrados recursivos y para qué sirve en un sistema que envejece?
   Pista: busca «recursive least squares forgetting factor battery».
5. ¿Qué es la previa de Zellner y Siow y qué distribución pone sobre los coeficientes?
   Pista: busca «Zellner Siow prior Cauchy».

## Para saber más

### Para saber más

- [Bayesian linear regression](https://en.wikipedia.org/wiki/Bayesian_linear_regression) · la regresión conjugada y sus fórmulas, en inglés
- [g-prior](https://en.wikipedia.org/wiki/G-prior) · la previa de Zellner, en inglés
- [Validating Bayesian inference algorithms with simulation-based calibration](https://arxiv.org/abs/1804.06788) · el artículo de Talts, Betancourt, Simpson, Vehtari y Gelman, en inglés
- [BAS](https://merliseclyde.github.io/BAS/) · el paquete de R de Merlise Clyde para seleccionar variables con previas g y sus mezclas, en inglés
- [SBC](https://hyunjimoon.github.io/SBC/) · el paquete de R para la calibración basada en simulación, en inglés
- [Linear regression in PyMC](https://www.pymc.io/projects/docs/en/stable/learn/core_notebooks/GLM_linear.html) · el modelo lineal en PyMC, en inglés
- [Bambi](https://bambinos.github.io/bambi/) · modelos bayesianos con fórmulas en Python, en inglés
- [BayesianRidge (scikit-learn)](https://scikit-learn.org/stable/modules/linear_model.html#bayesian-ridge-regression) · la regresión bayesiana con evidencia maximizada, en inglés

---

# El modelo lineal con otras previas y con residuos no esféricos

*La regresión del capítulo anterior tenía dos comodidades: una previa conjugada y errores normales, independientes y de varianza constante. Este capítulo las quita una por una con las mismas 30 baterías. Una previa independiente de la varianza se resuelve con un muestreador de Gibbs por bloques; ridge y lasso resultan ser la moda posterior con previa normal y de Laplace; la punta y losa y la herradura separan los regresores que importan de tres columnas de ruido; una batería con 2,5 h de menos pesa 0,15 en un modelo con errores t; una varianza que crece con la temperatura se modela, y unos errores AR(1) en el orden de prueba duplican el ancho del intervalo de la pendiente.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) resolvió la regresión con lápiz: previa normal-gamma, errores $\varepsilon\sim N(0,\sigma^2I)$ y una posterior que se escribe con cuatro fórmulas. Aquí se cambian las dos piezas. Primero la previa: independiente de $\sigma^2$, con picos en cero o con colas gruesas. Después la verosimilitud: errores con colas pesadas, con varianza que cambia o correlacionados. Un error con matriz de covarianza distinta de $\sigma^2I$ se llama **no esférico** (*non-spherical*): sus curvas de nivel ya no son esferas. Ninguno de esos cambios tiene posterior cerrada, pero todos se resuelven con el muestreo del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html) o con una malla de una dimensión.

**Observación 9.1** (La fábrica). Las 30 baterías de Celdas Ejemplo del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) (autonomía contra temperatura $T$ y ciclos $c$, conjunto `regresion` de `celdas.py`) vuelven en cuatro variantes simuladas con semilla 2026 a partir de la misma recta verdadera $13{,}2-0{,}045\,T-0{,}18\,c$; todas son ficticias. **Con un atípico**: la semilla elige la batería 26 (22,8 °C, 5,4 cientos de ciclos) y le resta 2,5 h, que quedan en 8,73. **Heterocedástica**: los mismos regresores con error de desviación $0{,}45\,e^{0{,}08(T-27)}$, de 0,17 h a 15 °C a 1,27 a 40 °C. **AR(1)**: las baterías se probaron de la más fría a la más caliente y el error sigue, en ese orden, $\varepsilon_t=0{,}7\,\varepsilon_{t-1}+u_t$ con desviación marginal 0,45. **Con ruido**: las 30 originales más tres columnas que no influyen en la autonomía: la humedad del almacén (%), la tensión de carga (V) y el mes de fabricación.

## Previas no conjugadas y el muestreador de Gibbs por bloques

> **Imagínalo así.** Dos personas cuelgan un cuadro. Una solo puede mover el clavo a la izquierda o a la derecha; la otra, solo subirlo o bajarlo. Se turnan: la primera lo deja en el mejor lugar horizontal para la altura que tiene, la segunda en la mejor altura para esa posición horizontal, y así. Ninguna resuelve el problema completo, pero con unas pocas vueltas el cuadro queda donde debe. El muestreador de Gibbs hace lo mismo con los coeficientes y la varianza, con una diferencia: en cada turno no pone el mejor valor, sino un valor al azar de la distribución que corresponde.

En la previa conjugada, la incertidumbre de $\beta$ se escala con $\sigma^2$: si el ruido resulta grande, la previa del proveedor se debilita sola. Muchas veces no se quiere eso: la hoja técnica dice $-0{,}05\pm0{,}02$ h por grado, sin importar cuánto ruido tengan las mediciones de la fábrica.

**Definición 9.2** (previa semiconjugada). La **previa semiconjugada** (*semi-conjugate prior*) del modelo lineal toma $\beta$ y $\sigma^2$ independientes, con GI la gamma inversa del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html):

$$
\beta\sim N_p(m_0,V_0),\qquad \sigma^2\sim\text{GI}(a_0,b_0).\tag{9.1}
$$

Con esa previa la posterior conjunta ya no es normal-gamma y la marginal de $\beta$ no es una $t$. Pero cada parámetro, con el otro fijo, sí tiene una distribución conocida.

**Proposición 9.3** (las condicionales completas del modelo lineal). Con la previa [(9.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-semi) y $y\mid\beta,\sigma^2\sim N_n(X\beta,\sigma^2I)$,

$$
\beta\mid\sigma^2,y\sim N_p(m_1,V_1),\quad V_1=\Bigl(V_0^{-1}+\tfrac{X'X}{\sigma^2}\Bigr)^{-1},\quad m_1=V_1\Bigl(V_0^{-1}m_0+\tfrac{X'y}{\sigma^2}\Bigr),\tag{9.2}
$$

$$
\sigma^2\mid\beta,y\sim\text{GI}\Bigl(a_0+\tfrac n2,\ b_0+\tfrac12\|y-X\beta\|^2\Bigr).\tag{9.3}
$$

**Demostración · [Proposición 9.3](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-condic).** La posterior conjunta es proporcional a

$$
(\sigma^2)^{-n/2}e^{-\|y-X\beta\|^2/(2\sigma^2)}\,e^{-\frac12(\beta-m_0)'V_0^{-1}(\beta-m_0)}\,(\sigma^2)^{-a_0-1}e^{-b_0/\sigma^2}.
$$

Con $\sigma^2$ fijo, lo que depende de $\beta$ es

$$
\exp\{-\frac12[\beta'(V_0^{-1}+X'X/\sigma^2)\beta-2\beta'(V_0^{-1}m_0+X'y/\sigma^2)]\},
$$

y completar el cuadrado como en el [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) da el núcleo de $N(m_1,V_1)$. Con $\beta$ fijo, lo que depende de $\sigma^2$ es

$$
(\sigma^2)^{-(a_0+n/2)-1}\exp\{-(b_0+\frac12\|y-X\beta\|^2)/\sigma^2\},
$$

el núcleo de la gamma inversa [(9.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cs). $\blacksquare$

∎

El **muestreador de Gibbs por bloques** (*blocked Gibbs sampler*) alterna las dos: saca el bloque completo $\beta^{(s)}$ de [(9.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cb) con $\sigma^{2(s-1)}$, luego $\sigma^{2(s)}$ de [(9.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cs) con $\beta^{(s)}$, y repite. Sacar los $p$ coeficientes juntos, y no uno por uno, evita el zigzag lento que producen los coeficientes correlacionados. Por qué la cadena converge a la posterior es materia de [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html); cómo se diagnostica, del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

**Ejemplo 9.4** (el proveedor, independiente del ruido). Con $m_0=(13;\ -0{,}05;\ -0{,}20)$, $V_0=\operatorname{diag}(1;\ 0{,}02^2;\ 0{,}1^2)$, $a_0=3$, $b_0=0{,}5$ y 6000 iteraciones (semilla 2026, las primeras 1000 descartadas), las medias posteriores son $13{,}2538$, $-0{,}0517$ y $-0{,}1614$, con intervalos del 95 % $(12{,}7036;\ 13{,}8202)$, $(-0{,}0695;\ -0{,}0340)$ y $(-0{,}2415;\ -0{,}0818)$, y $E(\sigma^2\mid y)=0{,}2114$. La autocorrelación de orden 1 de las cadenas es de 0,008 o menos: $\beta$ y $\sigma^2$ dependen poco entre sí a posteriori, y cada vuelta da una muestra casi independiente. Los números quedan muy cerca de la previa conjugada del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html), porque con 30 baterías $\sigma^2$ está bien determinada y casi no importa si la previa se escala con ella.

*Diagrama: **El Gibbs por bloques del modelo lineal.** Desde un $\sigma^2$ inicial, sacar los coeficientes de la normal [(9.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cb), sacar la varianza de la gamma inversa [(9.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-cs), guardar el par y volver; al final, descartar el calentamiento y diagnosticar.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-1))

*Diagrama: **La escalera.** El camino de las primeras diez iteraciones en el plano $(\beta_T,\sigma^2)$, desde un inicio lejano: tramos horizontales al actualizar $\beta$ y verticales al actualizar $\sigma^2$, hasta la nube de las muestras.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-2))

El mismo muestreador funciona con la previa conjugada. Ahí la condicional de $\beta$ es $N(m_n,\sigma^2V_n)$ y la de $\sigma^2$ es

$$
\text{GI}\bigl(a_n+\frac p2,\ b_n+\frac12(\beta-m_n)'V_n^{-1}(\beta-m_n)\bigr),
$$

por el teorema de la posterior conjugada del capítulo anterior; la ventaja es que se conoce la respuesta exacta, la $t_{36}$ de $\beta_T$, y se puede comprobar que el muestreador la encuentra.

> **Laboratorio interactivo: Gibbs por bloques animado: alterna la actualización de los coeficientes y de la varianza y mira la cadena avanzar en escalera**
>
> Con la previa conjugada del proveedor y las 30 baterías, la cadena empieza lejos ($\beta_T=0$, $\sigma^2=1{,}2$). «Un paso» hace una sola actualización: la de $\beta$ (tramo horizontal en el plano $(\beta_T,\sigma^2)$) o la de $\sigma^2$ (tramo vertical). «Correr hasta 2000» y «Hasta 10 000» avanzan por tandas sin trabar la página. Abajo, el histograma de las muestras de $\beta_T$ junto a la $t_{36}(-0{,}0515;\ 0{,}0081)$ exacta, y la lectura compara la media y la desviación simuladas con las exactas. ¿Cuántos pasos tarda en llegar a la nube?
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-3

## Ridge y lasso como estimadores MAP con previa normal y de Laplace

El estimador MAP (*maximum a posteriori*) es la moda de la posterior, el que minimiza la pérdida 0-1 en el [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html).

La regularización clásica, que [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/09-multicolinealidad-y-seleccion.html) y [Aprendizaje estadístico](https://aaramirez.github.io/aprendizaje-estadistico/02-regresion-y-regularizacion.html) presentan como penalizaciones, tiene una lectura bayesiana directa: cada penalización es menos el logaritmo de una previa. En esta sección y la siguiente las covariables están **estandarizadas** (media 0 y desviación 1), la respuesta centrada y el intercepto fuera, para que una sola escala de previa sirva a todos los coeficientes.

**Proposición 9.5** (ridge y lasso son modas posteriores). Con $\sigma^2$ fijo y $y\mid\beta\sim N(X\beta,\sigma^2I)$:

1. Si los $\beta_j$ son independientes $N(0,\sigma^2/\lambda)$, la moda posterior (el estimador MAP) es el estimador **ridge**

$$
\hat\beta_R=\arg\min_\beta\{\|y-X\beta\|^2+\lambda\|\beta\|_2^2\}=(X'X+\lambda I)^{-1}X'y.
$$

2. Si los $\beta_j$ son independientes con densidad de **Laplace** (*Laplace*, exponencial doble) $\pi(\beta_j)=\frac{\lambda}{4\sigma^2}e^{-\lambda|\beta_j|/(2\sigma^2)}$, la moda posterior es el estimador **lasso** $\hat\beta_L=\arg\min_\beta\{\|y-X\beta\|^2+\lambda\|\beta\|_1\}$.

**Demostración · [Proposición 9.5](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-map).** La moda maximiza $\log p(y\mid\beta)+\log\pi(\beta)$, es decir, minimiza $-2\sigma^2$ veces esa suma. Como $-2\sigma^2\log p(y\mid\beta)=\|y-X\beta\|^2+\text{cte}$, falta el término de la previa. En el caso normal,

$$
-2\sigma^2\log\pi(\beta)=-2\sigma^2\sum_j\bigl(-\frac{\lambda\beta_j^2}{2\sigma^2}\bigr)+\text{cte}=\lambda\|\beta\|_2^2+\text{cte};
$$

el objetivo es estrictamente convexo y su gradiente $-2X'(y-X\beta)+2\lambda\beta$ se anula en $(X'X+\lambda I)^{-1}X'y$. En el de Laplace,

$$
-2\sigma^2\log\pi(\beta)=-2\sigma^2\sum_j\bigl(-\frac{\lambda|\beta_j|}{2\sigma^2}\bigr)+\text{cte}=\lambda\|\beta\|_1+\text{cte}.
$$

Las constantes no cambian dónde está el mínimo. $\blacksquare$

∎

La diferencia entre los dos está en la forma de la previa en cero. La normal es redonda: su logaritmo tiene derivada cero en el origen, y empujar un coeficiente chico hasta cero no ahorra nada. La de Laplace tiene un pico: su logaritmo tiene pendiente $\pm\lambda/(2\sigma^2)$ en el origen, y si la verosimilitud empuja menos que eso, el coeficiente se queda exactamente en cero. Geométricamente, el lasso minimiza la suma de cuadrados en un rombo, y las elipses tocan el rombo con frecuencia en una esquina.

*Diagrama: **El círculo y el rombo.** Curvas de nivel de la suma de cuadrados alrededor de mínimos cuadrados en el plano de las dos pendientes estandarizadas, el círculo de la previa normal y el rombo de la de Laplace, del mismo radio, 0,15. El círculo se toca en $(-0{,}122;\ -0{,}087)$; el rombo, en la esquina $(-0{,}15;\ 0)$: lasso apaga los ciclos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-3))

**Ejemplo 9.6** (tres columnas de ruido). Con la variante con ruido y los cinco regresores estandarizados (temperatura, ciclos, humedad, tensión, mes), mínimos cuadrados da (−0,4596; −0,3135; 0,0267; −0,0160; 0,1579). Ridge con $\lambda=10$ encoge todos sin anular ninguno: (−0,3511; −0,2416; 0,0112; −0,0150; 0,0978). Lasso con $\lambda=10$ da $(-0{,}3108;\ -0{,}1451;\ 0;\ 0;\ 0)$. Al bajar $\lambda$ desde muy grande, los coeficientes del lasso salen de cero en este orden: temperatura en $\lambda=30{,}5$, ciclos en $20{,}5$, mes en $6{,}9$, humedad en $1{,}6$ y tensión en $1{,}1$. El mes, que no influye, entra antes que dos ruidos: por azar, en estas 30 baterías está algo asociado con la autonomía.

Una advertencia: la moda es un solo punto. La media posterior con previa de Laplace, el **lasso bayesiano** (*Bayesian lasso*) de Park y Casella (2008), **nunca** es exactamente cero, y su intervalo creíble da algo que el lasso no da: cuánta incertidumbre hay en cada coeficiente. Park y Casella lo calculan con un Gibbs por bloques, escribiendo la Laplace como una normal cuya varianza tiene distribución exponencial, una mezcla de escala como la de la $t$ de la sección 4.

## Previas de selección: *spike and slab* y herradura

Una previa de selección quiere decir, para cada regresor, «o no influye nada, o influye con un tamaño que no conozco». Hay dos maneras de escribirlo.

**Definición 9.7** (punta y losa). La previa de **punta y losa** (*spike and slab*; Mitchell y Beauchamp, 1988) introduce un indicador $\gamma_j\in\{0,1\}$ por regresor:

$$
\gamma_j\sim\text{Bernoulli}(w),\qquad \beta_j\mid\gamma_j\sim(1-\gamma_j)\,\delta_0+\gamma_j\,N(0,v_j),\tag{9.4}
$$

donde $\delta_0$ es la masa puntual en cero (la punta) y la normal ancha es la losa. La **probabilidad posterior de inclusión** (*posterior inclusion probability*, PIP) es $P(\gamma_j=1\mid y)$.

Cada vector $\gamma$ es un submodelo: con $k$ regresores hay $2^k$. Si la losa es la previa g del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html), la verosimilitud marginal de cada submodelo tiene forma cerrada y, con pocos regresores, la posterior se calcula **exacta** enumerándolos todos. Con muchos, George y McCulloch (1993) propusieron un Gibbs sobre los $\gamma_j$, que hoy se usa en los modelos de series estructurales.

**Ejemplo 9.8** (los 32 modelos). Con los cinco regresores de la variante con ruido, losa g con $g=n=30$ y los 32 submodelos igual de probables, las probabilidades de inclusión son: temperatura 1,000, ciclos 0,961, humedad 0,160, tensión 0,158 y mes 0,481. Los modelos más probables son {temperatura, ciclos} con 0,349 y {temperatura, ciclos, mes} con 0,334. El **modelo de probabilidad mediana** (Barbieri y Berger, 2004), el que incluye los regresores con PIP mayor que 1/2, es {temperatura, ciclos}: el correcto. El mes queda en duda, que es lo honesto con estos datos.

La **herradura** (*horseshoe*; Carvalho, Polson y Scott, 2010) consigue algo parecido sin indicadores, con una previa continua: una escala global $\tau$ para todos y una escala local $\lambda_j$ por coeficiente,

$$
\beta_j\mid\lambda_j,\tau\sim N(0,\lambda_j^2\tau^2),\qquad\lambda_j\sim C^+(0,1),\tag{9.5}
$$

con $C^+(0,1)$ la media Cauchy, la parte positiva de una Cauchy. La escala global encoge todo hacia cero; las locales, con colas de Cauchy, dejan escapar a los coeficientes que de verdad son grandes. El nombre sale del coeficiente de contracción.

**Proposición 9.9** (la herradura del coeficiente de contracción). En el problema de una media normal, $y\mid\beta\sim N(\beta,1)$ con $\beta\mid\lambda\sim N(0,\lambda^2)$ ($\tau=1$), la media posterior dado $\lambda$ es $E(\beta\mid y,\lambda)=(1-\kappa)\,y$ con $\kappa=1/(1+\lambda^2)$, y si $\lambda\sim C^+(0,1)$, entonces $\kappa\sim\text{Beta}(\frac12,\frac12)$. Por lo tanto $E(\beta\mid y)=\bigl(1-E(\kappa\mid y)\bigr)\,y$.

**Demostración · [Proposición 9.9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-kappa).** Dado $\lambda$, es la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) con precisión de la previa $1/\lambda^2$ y de los datos 1: la media posterior es $\frac{y}{1+1/\lambda^2}=\frac{\lambda^2}{1+\lambda^2}y=(1-\kappa)y$. Para la ley de $\kappa$: $\lambda=\sqrt{(1-\kappa)/\kappa}$ es decreciente en $\kappa\in(0,1)$, con

$$
|d\lambda/d\kappa|=\frac{1}{2\kappa^2}\sqrt{\kappa/(1-\kappa)}=\frac12\kappa^{-3/2}(1-\kappa)^{-1/2}.
$$

La densidad de $\lambda$ es $\frac2\pi(1+\lambda^2)^{-1}=\frac2\pi\kappa$, así que la de $\kappa$ es

$$
\frac2\pi\kappa\cdot\frac12\kappa^{-3/2}(1-\kappa)^{-1/2}=\frac1\pi\kappa^{-1/2}(1-\kappa)^{-1/2},
$$

la $\text{Beta}(\frac12,\frac12)$. La última igualdad es la ley de la esperanza total. $\blacksquare$

∎

La $\text{Beta}(\frac12,\frac12)$ tiene forma de U, de herradura: la previa pone mucha probabilidad en $\kappa\approx1$ (encoger todo) y en $\kappa\approx0$ (no encoger nada), y poca en el medio. La normal, en cambio, encoge todos los coeficientes por la misma fracción, $\tau^2/(1+\tau^2)$.

*Diagrama: **Tres previas y lo que hacen.** A la izquierda, las densidades normal, de Laplace y de herradura con la misma escala. A la derecha, la media posterior contra el valor observado: la normal es una recta de pendiente 1/2, la de Laplace corre los grandes una constante y la herradura deja los grandes casi intactos y aplasta los chicos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-4))

> **Laboratorio interactivo: Compara las previas normal, Laplace y herradura sobre los mismos coeficientes y mira cuáles se van a cero**
>
> Diez coeficientes verdaderos, seis en cero y cuatro de 1,5 a 6, se observan con ruido $N(0,1)$ (semilla 2026; «Otra semilla» cambia el ruido). La gráfica dibuja la media posterior $E(\beta\mid y)$ con cada previa y pone los diez valores observados sobre las curvas; la tabla da los números y marca en verde los que quedan a menos de 0,5 de cero; la casilla agrega la moda de Laplace, el lasso, que es exactamente cero en una franja. Mueve la escala global $\tau$: ¿con qué previa el error total es menor cuando $\tau$ es chico? ¿Y qué le pasa al coeficiente de 6 con la normal?
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-1

En PyMC, la herradura con $\tau\sim C^+(0,\tau_0)$, $\tau_0=\frac{p_0}{p-p_0}\frac{\sigma}{\sqrt n}$ y $p_0=2$ regresores esperados (la recomendación de Piironen y Vehtari, 2017) da para la variante con ruido las medias posteriores $-0{,}4302$ (temperatura), $-0{,}2393$ (ciclos), $0{,}0082$ (humedad), $-0{,}0090$ (tensión) y $0{,}0707$ (mes): los tres ruidos encogidos casi a cero, el mes menos, y la temperatura apenas tocada. La herradura es difícil de muestrear: con `target_accept=0.99` quedaron 9 transiciones divergentes de 4000, el mismo problema de geometría que el embudo de Neal del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html).

*Diagrama: **Selección con punta y losa, y el camino del lasso.** Las probabilidades de inclusión de los cinco regresores con la enumeración exacta, y los cinco coeficientes del lasso contra $\lambda$, que salen de cero en orden.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-5))

## Errores con colas pesadas: la t de Student como mezcla de normales

Un solo dato malo, una batería mal medida o mal registrada, puede mover mucho la recta de mínimos cuadrados, porque el error normal castiga los residuos grandes al cuadrado. La salida bayesiana no es borrar el dato, sino cambiar la verosimilitud por una con colas más gruesas: la $t$ de Student.

**Teorema 9.10** (la t de Student es una mezcla de normales). Si $\varepsilon\mid\lambda\sim N(0,\sigma^2/\lambda)$ y $\lambda\sim\text{Gamma}(\frac\nu2,\frac\nu2)$ (forma y tasa), entonces $\varepsilon\sim t_\nu(0,\sigma)$.

**Demostración · [Teorema 9.10](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-mezcla).** La densidad marginal es

$$
p(\varepsilon)=\int_0^\infty\sqrt{\tfrac{\lambda}{2\pi\sigma^2}}e^{-\lambda\varepsilon^2/(2\sigma^2)}\,\frac{(\nu/2)^{\nu/2}}{\Gamma(\nu/2)}\lambda^{\nu/2-1}e^{-\nu\lambda/2}\,d\lambda=\frac{(\nu/2)^{\nu/2}}{\Gamma(\nu/2)\sqrt{2\pi\sigma^2}}\int_0^\infty\lambda^{\frac{\nu+1}2-1}e^{-\lambda\frac{\nu+\varepsilon^2/\sigma^2}{2}}\,d\lambda.
$$

La integral es la de un núcleo gamma: vale $\Gamma(\frac{\nu+1}2)\bigl(\frac{\nu+\varepsilon^2/\sigma^2}2\bigr)^{-\frac{\nu+1}2}$. Reuniendo constantes,

$$
p(\varepsilon)=\frac{\Gamma(\frac{\nu+1}2)}{\Gamma(\frac\nu2)\sqrt{\nu\pi}\,\sigma}\bigl(1+\frac{\varepsilon^2}{\nu\sigma^2}\bigr)^{-\frac{\nu+1}2},
$$

la densidad de $t_\nu(0,\sigma)$. $\blacksquare$

∎

Cada dato tiene así su propia precisión $\lambda_i$. Esa variable latente es lo que vuelve fácil el muestreo: dados los $\lambda_i$, el modelo es una regresión normal con pesos, y dados los coeficientes, cada $\lambda_i$ tiene condicional gamma.

**Corolario 9.11** (el Gibbs de la regresión con errores t). En $y_i=x_i'\beta+\varepsilon_i$ con $\varepsilon_i\mid\lambda_i\sim N(0,\sigma^2/\lambda_i)$, $\lambda_i\sim\text{Gamma}(\frac\nu2,\frac\nu2)$ independientes, $\nu$ fijo y previa $\pi(\beta,\sigma^2)\propto1/\sigma^2$: $\beta\mid\lambda,\sigma^2,y\sim N\bigl(b_\lambda,\sigma^2(X'\Lambda X)^{-1}\bigr)$ con $\Lambda=\operatorname{diag}(\lambda_i)$ y $b_\lambda$ el estimador de mínimos cuadrados ponderados; $\sigma^2\mid\beta,\lambda,y\sim\text{GI}\bigl(\frac n2,\frac12\sum\lambda_ir_i^2\bigr)$ con $r_i=y_i-x_i'\beta$; y

$$
\lambda_i\mid\beta,\sigma^2,y\sim\text{Gamma}\Bigl(\frac{\nu+1}2,\ \frac{\nu+r_i^2/\sigma^2}2\Bigr),\qquad E(\lambda_i\mid\beta,\sigma^2,y)=\frac{\nu+1}{\nu+r_i^2/\sigma^2}.\tag{9.6}
$$

**Demostración · [Corolario 9.11](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-pesos).** Lo que depende de $\lambda_i$ en la posterior conjunta es

$$
\lambda_i^{1/2}e^{-\lambda_ir_i^2/(2\sigma^2)}\cdot\lambda_i^{\nu/2-1}e^{-\nu\lambda_i/2}=\lambda_i^{\frac{\nu+1}2-1}e^{-\lambda_i(\nu+r_i^2/\sigma^2)/2},
$$

el núcleo de la gamma de [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam); su media es forma sobre tasa. Lo que depende de $\beta$ es $\exp\{-\frac1{2\sigma^2}\sum\lambda_i(y_i-x_i'\beta)^2\}$, la normal centrada en mínimos cuadrados ponderados, como en la proposición de la previa de referencia del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) con los datos multiplicados por $\sqrt{\lambda_i}$. Lo que depende de $\sigma^2$ es $(\sigma^2)^{-n/2-1}\exp\{-\sum\lambda_ir_i^2/(2\sigma^2)\}$. $\blacksquare$

∎

El peso [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam) es la clave: un residuo de varias desviaciones recibe un peso chico y deja de arrastrar la recta.

*Diagrama: **La $t$ como mezcla.** Quince normales con varianzas sacadas de la gamma inversa, angostas y anchas, y su promedio, la $t_4$, con colas mucho más gruesas que la normal estándar.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-6))

**Ejemplo 9.12** (la batería 26). En la variante con un atípico, mínimos cuadrados da $(13{,}1523;\ -0{,}0463;\ -0{,}1925)$ con $s=0{,}6508$: la pendiente de los ciclos se infla de $-0{,}1549$ a $-0{,}1925$ y su intervalo se abre a $(-0{,}3290;\ -0{,}0559)$. Con errores $t_4$, previa $1/\sigma^2$ y 6000 iteraciones del Gibbs (semilla 2026, 1000 descartadas): $\beta_T=-0{,}0545$ con intervalo $(-0{,}0777;\ -0{,}0302)$ y $\beta_c=-0{,}1624$ con $(-0{,}2720;\ -0{,}0549)$, cerca de los valores sin el atípico. La media posterior del peso de la batería 26 es $E(\lambda_{26}\mid y)=0{,}154$; la mediana de los pesos de las otras 29, $1{,}086$.

*Diagrama: **El atípico y sus pesos.** La batería 26 y las demás, con tamaño según su peso en la $t_4$; la recta normal se inclina hacia el atípico, la $t$ casi coincide con la de los datos limpios.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-7))

> **Laboratorio interactivo: Agrega un dato atípico y compara la recta con errores normales y con errores t**
>
> Las 30 baterías con autonomía ajustada a 4 cientos de ciclos y el atípico de la semilla 2026 en naranja. Un clic o un toque mueve el atípico a otro lugar (una batería con 4 cientos de ciclos); «Sin atípico» lo quita. La recta azul es mínimos cuadrados; la verde, la moda posterior con errores $t_\nu$ y previa plana, calculada iterando los pesos [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam). El tamaño de cada punto es su peso. Lleva el atípico al extremo de la temperatura, donde tiene más palanca, y mueve $\nu$: con $\nu=30$ la $t$ casi es normal; con $\nu=1$, la Cauchy, el atípico casi no pesa.
>
> Haz clic (o toca) en la gráfica para mover el atípico, una batería con 4 cientos de ciclos, a esa temperatura y esa autonomía.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-2

¿Y si no se sabe cuánto pesan las colas? Se le pone previa a $\nu$, por ejemplo $\text{Gamma}(2;\ 0{,}1)$ (Juárez y Steel, 2010), de media 20, y los datos deciden. Esa es la práctica.

**Observación 9.13** (PyMC en Windows). En Windows sin compilador de C, PyTensor avisa que no encuentra `g++` y usa Python puro: el muestreo es más lento. Cada uno de los dos ajustes de la práctica tarda unos 6 a 10 segundos con 4 cadenas de 1000 muestras.

### Práctica (en la terminal): Errores t en PyMC: ¿detecta la posterior de ν las colas pesadas?

Vas a ajustar la regresión con errores $t$ y $\nu$ desconocido a las 30 baterías y a la versión con la batería 26 rebajada 2,5 h. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `errores_t.py` en esa carpeta.

```
"""Regresión con errores t de Student en PyMC, con y sin un dato atípico.

Uso: python errores_t.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pymc as pm
from celdas import cargar

pd.set_option("display.width", 200)
pd.set_option("display.max_columns", 20)

limpio = cargar("regresion")
sucio = limpio.copy()
rng = np.random.default_rng(2026)
i = int(rng.integers(30))                        # la semilla elige la batería
sucio.loc[i, "horas"] = round(sucio.loc[i, "horas"] - 2.5, 2)
print("atípico: batería", i + 1, sucio.loc[i].to_dict())

def ajustar(d):
    with pm.Model():
        b0 = pm.Normal("b0", 12, 5)
        bT = pm.Normal("bT", 0, 1)
        bc = pm.Normal("bc", 0, 1)
        sigma = pm.HalfNormal("sigma", 1)
        nu = pm.Gamma("nu", alpha=2, beta=0.1)   # previa de los grados de libertad, media 20
        mu = b0 + bT * d.temperatura.to_numpy() + bc * d.ciclos.to_numpy()
        pm.StudentT("horas", nu=nu, mu=mu, sigma=sigma, observed=d.horas.to_numpy())
        return pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, progressbar=False)

res = {}
for nombre, d in [("limpio", limpio), ("con atípico", sucio)]:
    t0 = time.time()
    res[nombre] = ajustar(d)
    print(f"\n{nombre} ({time.time() - t0:.0f} s)")
    print(az.summary(res[nombre], ci_prob=0.95, round_to=4))
    nu = res[nombre].posterior["nu"].to_numpy().ravel()
    print("mediana de nu:", round(np.median(nu), 1), " P(nu < 10):", round((nu < 10).mean(), 3))

x = np.linspace(0, 60, 300)
for nombre, color in [("limpio", "tab:blue"), ("con atípico", "tab:red")]:
    nu = res[nombre].posterior["nu"].to_numpy().ravel()
    plt.hist(nu, bins=60, range=(0, 60), density=True, alpha=0.5, color=color, label=nombre)
plt.plot(x, x * np.exp(-0.1 * x) * 0.01, "k--", label="previa Gamma(2; 0,1)")
plt.xlabel("grados de libertad ν")
plt.legend()
plt.savefig("errores_t.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python errores_t.py
```

**Qué observar:** el programa elige la batería 26 y la deja en 8,73 h. Con los datos limpios, la posterior de $\nu$ es ancha y se parece a la previa: mediana 18,7, media 22,0 y $P(\nu<10\mid y)=0{,}183$; con 30 baterías normales no hay evidencia de colas gruesas. Con el atípico, la posterior se corre a la izquierda: mediana 8,8 y $P(\nu<10\mid y)=0{,}563$; un solo dato a más de cinco desviaciones basta para que el modelo prefiera colas gruesas. Las pendientes casi no cambian entre los dos ajustes ($\beta_T$: $-0{,}0543$ y $-0{,}0524$; $\beta_c$: $-0{,}1542$ y $-0{,}1698$), mientras que con errores normales $\beta_c$ habría pasado a $-0{,}1925$. El histograma muestra las dos posteriores de $\nu$ y la previa.

## Heterocedasticidad: modelar la varianza

En la variante heterocedástica, las baterías que trabajan en calor varían más. [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/08-heterocedasticidad-y-autocorrelacion.html) lo trata con mínimos cuadrados ponderados y con los errores estándar robustos de White; aquí la varianza se vuelve parte del modelo y su parámetro tiene posterior:

$$
y_i\sim N(x_i'\beta,\ \sigma_i^2),\qquad \log\sigma_i=\gamma_0+\gamma_1(T_i-27).\tag{9.7}
$$

El logaritmo garantiza $\sigma_i>0$ con cualquier $\gamma$; centrar la temperatura en 27 °C hace que $\sigma_0=e^{\gamma_0}$ sea la desviación de una batería típica.

**Proposición 9.14** (la posterior de γ₁ en una dimensión). Con previas planas en $\beta$, $\log\sigma_0$ y $\gamma_1$ y pesos $w_i=e^{-2\gamma_1(T_i-27)}$, $W=\operatorname{diag}(w_i)$ y la suma de cuadrados de los errores ponderada, SCE, dado $\gamma_1$ la posterior de $\beta$ es $t_{n-p}\bigl(b_W,\ s_W^2(X'WX)^{-1}\bigr)$ con $b_W$ el estimador de mínimos cuadrados ponderados y $s_W^2=\text{SCE}_W/(n-p)$, y la marginal de $\gamma_1$ es

$$
\pi(\gamma_1\mid y)\propto|W|^{1/2}\,|X'WX|^{-1/2}\,\text{SCE}_W^{-(n-p)/2},\qquad \text{SCE}_W=\sum_iw_i(y_i-x_i'b_W)^2.\tag{9.8}
$$

**Demostración · [Proposición 9.14](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-hetpost).** Con $\sigma_i^2=\sigma_0^2/w_i$, la verosimilitud es

$$
\prod_i\sqrt{w_i}\,(2\pi\sigma_0^2)^{-1/2}\exp\{-w_i(y_i-x_i'\beta)^2/(2\sigma_0^2)\}=|W|^{1/2}(2\pi\sigma_0^2)^{-n/2}\exp\{-\|W^{1/2}(y-X\beta)\|^2/(2\sigma_0^2)\}.
$$

Dado $\gamma_1$, es la regresión normal con datos $W^{1/2}y$ y diseño $W^{1/2}X$, con el factor extra $|W|^{1/2}$, que no depende de $\beta$ ni de $\sigma_0$. La previa plana en $\log\sigma_0$ es $\pi(\sigma_0^2)\propto1/\sigma_0^2$, y la proposición de la previa de referencia del [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) da la $t$. Al integrar $\beta$ queda $|X'WX|^{-1/2}$ por la integral gaussiana y $(\sigma_0^2)^{p/2}$; al integrar $\sigma_0^2$,

$$
\int(\sigma_0^2)^{-(n-p)/2-1}e^{-\text{SCE}_W/(2\sigma_0^2)}d\sigma_0^2\propto\text{SCE}_W^{-(n-p)/2}.
$$

Junto con $|W|^{1/2}$, es [(9.8)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-hetg). $\blacksquare$

∎

Con una sola dimensión, la marginal [(9.8)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-hetg) se evalúa en una malla fina y no hace falta muestrear.

**Ejemplo 9.15** (más calor, más dispersión). Con la variante heterocedástica, mínimos cuadrados da $(13{,}0881;\ -0{,}0370;\ -0{,}1996)$ con $s=0{,}4489$. La posterior de $\gamma_1$, en una malla de 3001 puntos, tiene media $0{,}0551$ e intervalo del 95 % $(0{,}0201;\ 0{,}0940)$, con $P(\gamma_1>0\mid y)=0{,}9993$ (la verdad es 0,08). En la moda, $\gamma_1=0{,}0530$, los coeficientes ponderados son $(13{,}1042;\ -0{,}0407;\ -0{,}1802)$ y $\sigma_0=0{,}3678$: la desviación estimada va de 0,195 h a 15 °C a 0,733 h a 40 °C. La banda predictiva con varianza constante tiene unas $\pm0{,}88$ h en todas partes; la modelada, $\pm0{,}38$ h a 15 °C y $\pm1{,}44$ h a 40 °C. Son semianchos sin la incertidumbre de los coeficientes; el laboratorio 4 la suma y da un poco más.

*Diagrama: **El embudo.** Las baterías de la variante heterocedástica, que se abren hacia el calor, con la banda constante, que sobra en frío y falta en calor, y la banda modelada, que sigue al embudo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-8))

> **Laboratorio interactivo: Heterocedasticidad: haz crecer la varianza con x y compara la banda predictiva con varianza constante y con varianza modelada**
>
> «Datos del capítulo» carga la variante heterocedástica; el deslizador $\gamma$ simula otras (con semilla) en que la desviación es $0{,}45\,e^{\gamma(T-27)}$. La gráfica dibuja las dos bandas del 95 %; abajo, la posterior de $\gamma_1$ de [(9.8)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-hetg) con la verdad en discontinua. La lectura da cuántas baterías caen fuera de cada banda y su ancho a 15 y a 40 °C. Con $\gamma=0$, ¿la posterior de $\gamma_1$ incluye el cero? ¿Desde qué $\gamma$ deja de incluirlo?
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-4

## Errores autocorrelacionados AR(1) en la regresión bayesiana

Las 30 baterías de la variante AR(1) se probaron una tras otra en una cámara que se calentaba. Si algo del banco de pruebas (la calibración del medidor, la humedad del día) cambia despacio, los errores de baterías consecutivas se parecen: una racha de residuos positivos, luego una de negativos.

**Definición 9.16** (regresión con errores AR(1)). En el orden de medición $t=1,\dots,n$, $y_t=x_t'\beta+\varepsilon_t$ con

$$
\varepsilon_t=\rho\,\varepsilon_{t-1}+u_t,\qquad u_t\sim N(0,\sigma_u^2)\ \text{independientes},\qquad |\rho|<1,\tag{9.9}
$$

y $\varepsilon_1\sim N\bigl(0,\sigma_u^2/(1-\rho^2)\bigr)$, la distribución estacionaria. Es el **proceso autorregresivo de orden 1** (*first-order autoregressive process*, AR(1)) de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/temario.html).

**Proposición 9.17** (la verosimilitud AR(1) es una regresión transformada). Sean $y^*_1=\sqrt{1-\rho^2}\,y_1$, $y^*_t=y_t-\rho y_{t-1}$ para $t\ge2$, y $X^*$ con las mismas operaciones sobre las filas de $X$ (la **transformación de Prais y Winsten**). Entonces

$$
p(y\mid\beta,\sigma_u^2,\rho)=\sqrt{1-\rho^2}\,(2\pi\sigma_u^2)^{-n/2}\exp\Bigl\{-\frac{\|y^*-X^*\beta\|^2}{2\sigma_u^2}\Bigr\}.\tag{9.10}
$$

**Demostración · [Proposición 9.17](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-pw).** Por la regla de la cadena, $p(\varepsilon_1,\dots,\varepsilon_n)=p(\varepsilon_1)\prod_{t\ge2}p(\varepsilon_t\mid\varepsilon_{t-1})$, porque $\varepsilon_t$ depende del pasado solo por $\varepsilon_{t-1}$. El primer factor es

$$
\sqrt{\tfrac{1-\rho^2}{2\pi\sigma_u^2}}\exp\{-\frac{(1-\rho^2)\varepsilon_1^2}{2\sigma_u^2}\}
$$

y cada uno de los otros,

$$
(2\pi\sigma_u^2)^{-1/2}\exp\{-\frac{(\varepsilon_t-\rho\varepsilon_{t-1})^2}{2\sigma_u^2}\}.
$$

Con $\varepsilon_t=y_t-x_t'\beta$, se tiene $\sqrt{1-\rho^2}\,\varepsilon_1=y^*_1-x^{*\prime}_1\beta$ y $\varepsilon_t-\rho\varepsilon_{t-1}=y^*_t-x^{*\prime}_t\beta$; la suma de los cuadrados es $\|y^*-X^*\beta\|^2$. El cambio de variable de $\varepsilon$ a $y$ es una traslación, con jacobiano 1. $\blacksquare$

∎

Con previas $\pi(\beta,\sigma_u^2)\propto1/\sigma_u^2$ y $\rho$ uniforme en $(-1,1)$, el Gibbs tiene tres bloques. Dado $\rho$, [(9.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-pw) es una regresión normal con datos transformados: $\beta$ es normal y $\sigma_u^2$ gamma inversa, como en la sección 1. Dados $\beta$ y $\sigma_u^2$, con $e_t=y_t-x_t'\beta$,

$$
\pi(\rho\mid\beta,\sigma_u^2,y)\propto\sqrt{1-\rho^2}\,\exp\Bigl\{-\frac{(1-\rho^2)e_1^2+\sum_{t\ge2}(e_t-\rho e_{t-1})^2}{2\sigma_u^2}\Bigr\},\qquad|\rho|<1,\tag{9.11}
$$

casi una normal truncada de media $\sum e_te_{t-1}/\sum_{t\ge2}e_{t-1}^2$; como es de una dimensión, se muestrea en una malla. También se puede integrar $\beta$ y $\sigma_u^2$ como en la [Proposición 9.14](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-hetpost) y dejar $\rho$ en una malla.

**Ejemplo 9.18** (la cámara que se calienta). Con la variante AR(1), mínimos cuadrados da $(12{,}7070;\ -0{,}0338;\ -0{,}1394)$, $s=0{,}2555$, y los residuos, en el orden de prueba, tienen autocorrelación de orden 1 de $0{,}451$ y estadístico de Durbin-Watson $1{,}073$. Ignorando la correlación, el intervalo del 95 % de $\beta_T$ es $(-0{,}0454;\ -0{,}0222)$: la verdad, $-0{,}045$, queda en el borde. El Gibbs de tres bloques, con 6000 iteraciones (semilla 2026, 1000 descartadas), da $E(\rho\mid y)=0{,}5565$ con intervalo $(0{,}1969;\ 0{,}9352)$, $\beta_T=-0{,}0315$ con $(-0{,}0540;\ -0{,}0039)$ y $\beta_c=-0{,}1329$ con $(-0{,}1730;\ -0{,}0944)$. Integrando en una malla de $\rho$, el intervalo de $\beta_T$ es $(-0{,}053;\ -0{,}005)$ y $E(\rho\mid y)=0{,}553$: lo mismo, salvo el error de Monte Carlo. El intervalo de $\beta_T$ es el doble de ancho que el que ignora la correlación, y el de $\beta_c$ casi no cambia.

¿Por qué solo cambia el de la temperatura? Porque las baterías se probaron en orden de temperatura: el regresor también avanza despacio en el tiempo, y una racha de errores positivos se confunde con un cambio de pendiente. Los ciclos, en cambio, saltan de una batería a otra sin orden, y la correlación del error se promedia. La regla general: ignorar la autocorrelación subestima la incertidumbre de los coeficientes de los regresores que también están autocorrelacionados.

*Diagrama: **Rachas y su costo.** Los residuos de mínimos cuadrados en el orden de prueba, en rachas, y las dos posteriores de $\beta_T$: la angosta que ignora $\rho$ y la ancha que lo modela.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-9))

> **Laboratorio interactivo: Errores AR(1): mueve ρ y compara la posterior de la pendiente cuando se modela la autocorrelación y cuando se ignora**
>
> «Datos del capítulo» carga la variante AR(1); el deslizador $\rho$, de $-0{,}5$ a $0{,}95$, simula otras (con semilla) con la misma desviación marginal. Arriba, los residuos de mínimos cuadrados en el orden de prueba; abajo, la posterior de $\beta_T$ ignorando $\rho$, una $t_{27}$, y modelándolo, la mezcla sobre una malla de $\rho$ de las $t$ de la regresión transformada. La lectura da los dos intervalos, su ancho y si contienen la verdad. Con $\rho$ negativo, ¿cuál de los dos es más ancho? Cambia la semilla con $\rho=0{,}9$ y cuenta cuántas veces el intervalo que ignora $\rho$ deja afuera el $-0{,}045$.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-lab-5

*Diagrama: **Qué cambiar en el error.** Ajustar con errores normales y preguntar a los residuos: ¿colas gruesas? errores $t$; ¿dispersión que crece? modelar $\log\sigma$; ¿rachas en el orden de medición? AR(1). Después, reajustar y comparar con LOO (validación cruzada dejando uno fuera, del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html)), factores de Bayes y comprobaciones predictivas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#09-diagrama-10))

> **En la práctica.** **Previas y errores a la medida.** En R, `brms` escribe todo esto en una línea: `family = student()` para errores $t$, `bf(horas ~ temperatura + ciclos, sigma ~ temperatura)` para modelar la varianza (la **regresión distribucional**) y `autocor = ar()` para errores AR; la herradura es `prior(horseshoe(), class = "b")`, y `projpred` selecciona variables proyectando la posterior del modelo completo. En Python, PyMC tiene `pm.StudentT`, `pm.Laplace` y `pm.HalfCauchy`, y Bambi acepta las mismas fórmulas que `brms`. `glmnet` (R) y `scikit-learn` calculan el camino completo del lasso en milisegundos. La punta y losa vive en los modelos de series estructurales bayesianas: el paquete `bsts` y la herramienta `CausalImpact` de Google, que mide el efecto de una campaña o de un cambio de precio, la usan para elegir qué series de control entran a la regresión. En `statsmodels`, `GLSAR` ajusta la regresión con errores AR por mínimos cuadrados generalizados, el equivalente clásico de esta sección.

## Ejercicios

**Ejercicio 9.1** ★☆☆. En una regresión con errores $t_4$, $\sigma=0{,}5$, una batería tiene residuo $r=1{,}5$ y otra $r=0{,}2$. Calcula el peso $E(\lambda_i\mid\beta,\sigma^2,y)$ de cada una.

**Pista.** Usa [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam): $(\nu+1)/(\nu+r^2/\sigma^2)$.

**Solución.** Para $r=1{,}5$: $r^2/\sigma^2=9$ y el peso es $5/13=0{,}385$. Para $r=0{,}2$: $r^2/\sigma^2=0{,}16$ y el peso es $5/4{,}16=1{,}202$. La batería a tres desviaciones pesa un tercio de la típica.

**Ejercicio 9.2** ★☆☆. En el problema de medias normales $y_j\sim N(\beta_j,1)$ con previa de Laplace, el lasso es $\hat\beta_j=\operatorname{sign}(y_j)\max(|y_j|-c,0)$. Con $c=1{,}41$, calcula $\hat\beta_j$ para $y_j=0{,}8$, $-2{,}0$ y $3{,}0$.

**Pista.** Es un umbral suave: resta $c$ al valor absoluto, si queda positivo.

**Solución.** $0$, $-0{,}59$ y $1{,}59$. Los valores chicos van exactamente a cero y los grandes se corren $1{,}41$ hacia cero.

**Ejercicio 9.3** ★☆☆. Con las probabilidades de inclusión del ejemplo de los 32 modelos (temperatura 1,000, ciclos 0,961, humedad 0,160, tensión 0,158, mes 0,481), ¿qué variables tiene el modelo de probabilidad mediana? ¿Y si el mes hubiera tenido 0,52?

**Pista.** Incluye las de PIP mayor que 1/2.

**Solución.** {temperatura, ciclos}. Con 0,52, {temperatura, ciclos, mes}: el criterio es un umbral, y un regresor cerca de 1/2 merece mirar los datos con más cuidado.

**Ejercicio 9.4** ★★☆. Con la previa normal $\beta\sim N(0,\tau^2)$ en el problema $y\sim N(\beta,1)$, demuestra que $E(\beta\mid y)=\frac{\tau^2}{1+\tau^2}y$ y compara con la herradura: ¿qué fracción encoge cada una a un valor observado de 6 si $\tau=1$?

**Pista.** Es la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html). Para la herradura usa la [Proposición 9.9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#bay09-kappa) y la gráfica del diagrama 4.

**Solución.** Precisiones 1 y $1/\tau^2$: media $\frac{y}{1+1/\tau^2}=\frac{\tau^2}{1+\tau^2}y$. Con $\tau=1$, la normal da 3: encoge a la mitad, sea cual sea $y$. La herradura da cerca de 5,66: con $y$ grande, $E(\kappa\mid y)$ es chico porque los $\lambda$ grandes explican mejor el dato, y casi no encoge.

**Ejercicio 9.5** ★★☆. Para la variante AR(1), las dos primeras baterías del orden de prueba tienen $(T,c,y)=(10{,}4;\ 4{,}0;\ 11{,}66)$ y $(16{,}2;\ 3{,}5;\ 11{,}67)$. Con $\rho=0{,}7$, escribe las dos primeras filas de $y^*$ y de $X^*$ de la transformación de Prais y Winsten.

**Pista.** $\sqrt{1-0{,}49}=0{,}7141$.

**Solución.** Fila 1: $y^*_1=0{,}7141\cdot11{,}66=8{,}327$ y $x^*_1=(0{,}7141;\ 7{,}427;\ 2{,}857)$. Fila 2: $y^*_2=11{,}67-0{,}7\cdot11{,}66=3{,}508$ y $x^*_2=(1-0{,}7;\ 16{,}2-7{,}28;\ 3{,}5-2{,}8)$, es decir, $x^*_2=(0{,}3;\ 8{,}92;\ 0{,}7)$.

**Ejercicio 9.6** ★★☆. Demuestra que si se descarta el primer factor de [(9.10)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-pw) (la verosimilitud condicional) y la previa de $\rho$ es uniforme en $(-1,1)$, la condicional completa de $\rho$ es una normal truncada a $(-1,1)$ con media $\hat\rho=\sum_{t\ge2}e_te_{t-1}/\sum_{t\ge2}e_{t-1}^2$ y varianza $\sigma_u^2/\sum_{t\ge2}e_{t-1}^2$.

**Pista.** Desarrolla $\sum(e_t-\rho e_{t-1})^2$ como un polinomio de grado 2 en $\rho$ y completa el cuadrado.

**Solución.** $\sum(e_t-\rho e_{t-1})^2=\rho^2S_{11}-2\rho S_{01}+S_{00}$ con $S_{11}=\sum e_{t-1}^2$ y $S_{01}=\sum e_te_{t-1}$. Completando el cuadrado, $S_{11}(\rho-S_{01}/S_{11})^2+\text{cte}$, y la condicional es proporcional a $\exp\{-S_{11}(\rho-\hat\rho)^2/(2\sigma_u^2)\}$ en $(-1,1)$: normal truncada de media $\hat\rho$ y varianza $\sigma_u^2/S_{11}$.

**Ejercicio 9.7** ★★★. Demuestra que la densidad de Laplace es una mezcla de escala de normales: si $\beta\mid s\sim N(0,s)$ y $s\sim\text{Exp}(\text{tasa }a^2/2)$, entonces $p(\beta)=\frac a2e^{-a|\beta|}$.

**Pista.** Usa

$$
\int_0^\infty s^{-1/2}e^{-u/s-vs}\,ds=\sqrt{\pi/v}\,e^{-2\sqrt{uv}}
$$

con $u=\beta^2/2$ y $v=a^2/2$.

**Solución**

$$
p(\beta)=\int_0^\infty(2\pi s)^{-1/2}e^{-\beta^2/(2s)}\frac{a^2}2e^{-a^2s/2}ds=\frac{a^2}{2\sqrt{2\pi}}\sqrt{\frac{\pi}{a^2/2}}\,e^{-2\sqrt{\beta^2a^2/4}}=\frac{a^2}{2\sqrt{2\pi}}\cdot\frac{\sqrt{2\pi}}{a}e^{-a|\beta|}=\frac a2e^{-a|\beta|}.
$$

**Ejercicio 9.8** ★★★. En la regresión con errores $t_\nu$ y $\nu\to\infty$, demuestra que la condicional [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam) se concentra en $\lambda_i=1$ y que el Gibbs se reduce al de errores normales.

**Pista.** Calcula la media y la varianza de la gamma de [(9.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html#eq:bay09-lam) y haz tender $\nu$ a infinito.

**Solución.** La media es $\frac{\nu+1}{\nu+r_i^2/\sigma^2}\to1$ y la varianza, forma sobre tasa al cuadrado,

$$
\frac{(\nu+1)/2}{((\nu+r_i^2/\sigma^2)/2)^2}=\frac{2(\nu+1)}{(\nu+r_i^2/\sigma^2)^2}\to0.
$$

Por Chebyshev, $\lambda_i\to1$ en probabilidad, $\Lambda\to I$, y las condicionales de $\beta$ y $\sigma^2$ son las de la regresión normal con previa $1/\sigma^2$.

**Ejercicio 9.9** ★★☆. Con $\gamma_1=0{,}0530$ y $\sigma_0=0{,}3678$ (la moda de la variante heterocedástica), calcula la desviación del error a 10 °C y a 44 °C y el cociente entre ellas.

**Pista.** $\sigma(T)=\sigma_0e^{\gamma_1(T-27)}$.

**Solución.** A 10 °C, $0{,}3678\,e^{-0{,}901}=0{,}149$; a 44 °C, $0{,}3678\,e^{0{,}901}=0{,}906$. El cociente es $e^{0{,}053\cdot34}=e^{1{,}802}=6{,}06$: una batería en calor es seis veces más incierta que una en frío.

## Con la IA

### Prompt para la IA: ¿Qué previa para mis coeficientes?

```
Te voy a describir mi regresión: cuántos regresores tengo, cuántas observaciones, si espero que pocos o muchos influyan y si están correlacionados. Recomiéndame entre previa normal, Laplace, punta y losa y herradura, dime qué hiperparámetro tendría que fijar en cada una y cómo comprobaría con una predictiva previa que la escala es razonable.
```

### Prompt para la IA: Revisa mi Gibbs con errores t

```
Te paso mi código de un muestreador de Gibbs para una regresión con errores t de Student con variables latentes de precisión. Revisa que las condicionales completas de los coeficientes, la varianza y las precisiones latentes estén bien escritas (forma, tasa o escala) y señálame el primer error sin reescribir el código.
```

## La idea clave

Fuera de la previa conjugada y del error esférico no hay fórmulas cerradas, pero casi siempre hay condicionales completas sencillas, y un Gibbs por bloques las alterna. Las penalizaciones son previas: ridge es la moda con previa normal y lasso con previa de Laplace, cuyo pico en cero produce ceros exactos. La punta y losa calcula la probabilidad de que cada regresor importe, y la herradura encoge los chicos y respeta los grandes. Del lado del error, la $t$ es una mezcla de normales cuyas precisiones latentes bajan el peso de los atípicos; la varianza puede depender de un regresor, y los errores AR(1) se manejan transformando los datos. Cada supuesto que se cambia se nota en las cifras: un atípico pesa 0,15, la banda se abre con el calor y el intervalo de la pendiente se duplica. **Cada técnica de regularización es una previa, y cada supuesto sobre el error es una verosimilitud que se puede cambiar.**

## Pruébate

### Pruébate

- **¿Qué tiene de distinto la previa semiconjugada de la conjugada?**
  Respuesta: Que la previa de los coeficientes no se escala con $\sigma^2$: $\beta$ y $\sigma^2$ son independientes a priori.
- **¿Qué distribuciones alterna el Gibbs por bloques del modelo lineal?**
  Respuesta: Una normal para el bloque de coeficientes y una gamma inversa para la varianza.
- **¿Por qué el lasso da ceros exactos y ridge no?**
  Respuesta: Porque la previa de Laplace tiene un pico en cero, con pendiente distinta de cero en su logaritmo; la normal es redonda.
- **¿Qué es la probabilidad posterior de inclusión?**
  Respuesta: La probabilidad, dados los datos, de que el indicador de un regresor valga 1 en una previa de punta y losa.
- **¿Por qué la $t$ es más robusta que la normal?**
  Respuesta: Porque es una mezcla de normales con precisiones latentes, y un residuo grande recibe un peso chico.
- **¿Qué hace la transformación de Prais y Winsten?**
  Respuesta: Convierte la regresión con errores AR(1) en una regresión con errores independientes, restando a cada dato $\rho$ veces el anterior.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la herradura regularizada de Piironen y Vehtari y qué problema de la herradura original corrige?
   Pista: busca «regularized horseshoe Piironen Vehtari slab».
2. ¿Qué es la previa R2-D2 (de *R² induced Dirichlet decomposition*) y por qué pone la previa sobre el coeficiente de determinación?
   Pista: busca «R2-D2 prior Zhang Bondell».
3. ¿Cómo se hace una regresión cuantílica bayesiana con la distribución de Laplace asimétrica?
   Pista: busca «Bayesian quantile regression asymmetric Laplace Yu Moyeed».
4. ¿Qué es la selección de variables por proyección predictiva y en qué se diferencia de mirar las probabilidades de inclusión?
   Pista: busca «projection predictive variable selection projpred».
5. ¿Qué es un modelo GARCH (heterocedasticidad condicional autorregresiva generalizada) y cómo se estima de forma bayesiana una varianza que cambia en el tiempo?
   Pista: busca «Bayesian GARCH estimation MCMC» (MCMC: Monte Carlo con cadenas de Markov).

## Para saber más

### Para saber más

- [Gibbs sampling](https://en.wikipedia.org/wiki/Gibbs_sampling) · el muestreador de Gibbs, en inglés
- [Spike-and-slab regression](https://en.wikipedia.org/wiki/Spike-and-slab_regression) · la previa de punta y losa, en inglés
- [Handling sparsity via the horseshoe](https://proceedings.mlr.press/v5/carvalho09a.html) · el artículo de Carvalho, Polson y Scott que presentó la herradura, en inglés
- [Sparsity information and regularization in the horseshoe and other shrinkage priors](https://arxiv.org/abs/1707.01694) · Piironen y Vehtari, la escala global y la herradura regularizada, en inglés
- [Estimating distributional models with brms](https://cran.r-project.org/web/packages/brms/vignettes/brms_distreg.html) · modelar la varianza con brms, en inglés
- [GLSAR (statsmodels)](https://www.statsmodels.org/stable/generated/statsmodels.regression.linear_model.GLSAR.html) · la regresión con errores AR por mínimos cuadrados generalizados, en inglés
- [CausalImpact](https://google.github.io/CausalImpact/CausalImpact.html) · series estructurales bayesianas con punta y losa, en inglés

---

# Regresión no lineal y modelos lineales generalizados bayesianos

*La fábrica puso 60 celdas en un banco de 30 a 70 °C y 24 fallaron. La pregunta es a qué temperatura falla la mitad, y la respuesta bayesiana es una distribución: 53,9 °C, entre 51,0 y 56,9. No hay fórmula que la dé. La verosimilitud de una logística, de una Poisson o de una curva en S no se combina con ninguna previa en una familia conocida, y la posterior se obtiene con una malla o con un muestreador. Este capítulo arma esas verosimilitudes, demuestra por qué la de un modelo lineal generalizado con previa normal tiene una sola cima, y muestra lo que el muestreador sufre cuando los parámetros no se distinguen, cuando los datos se separan o cuando la parametrización dibuja una cresta.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 8](https://aaramirez.github.io/mate-estadistica-bayesiana/08-modelo-lineal-bayesiano.html) resolvió la regresión lineal con lápiz: con errores normales y previa conjugada, la posterior es otra normal-gamma inversa. El [cap. 9](https://aaramirez.github.io/mate-estadistica-bayesiana/09-otras-previas-y-residuos-no-esfericos.html) cambió la previa y los errores y ya necesitó el muestreo de Gibbs. Aquí la que cambia es la media: la respuesta depende de los parámetros de forma no lineal, o su distribución no es normal. La máxima verosimilitud de estos modelos está en [Modelos lineales, cap. 11](https://aaramirez.github.io/mate-modelos-lineales/11-regresion-logistica-y-glm.html); los muestreadores, en el [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html). Este capítulo los junta.

## La función de verosimilitud de un modelo no lineal

> **Imagínalo así.** Con el modelo lineal, la posterior era una ciudad con mapa: se llega por la autopista de una fórmula. Con un modelo no lineal es una sierra con niebla. Se puede medir la altura en cualquier punto en que uno se pare, pero no hay mapa: para conocer la forma de la sierra hay que caminarla. La altura es la verosimilitud por la previa; caminar es lo que hace el muestreador.

**Observación 10.1** (La fábrica). Celdas Ejemplo, la fábrica de celdas de ion de litio del curso, trae dos ensayos nuevos (ficticios, de `celdas.py` con semilla 2026). En el **banco**, 60 celdas se calientan a una temperatura fija entre 30 y 70 °C, de 4 en 4 grados, y se anota si fallan: fallan 24. En la **degradación**, una celda se carga y descarga 1500 veces y cada 100 ciclos se mide cuánta capacidad perdió: de 0 % al principio a unos 24 % al final, con forma de S.

**Definición 10.2** (regresión no lineal). Un **modelo de regresión no lineal** (*nonlinear regression model*) es $y_i=f(x_i;\theta)+\varepsilon_i$ con $\varepsilon_i$ independientes $N(0,\sigma^2)$ y $f$ no lineal en el parámetro $\theta\in\mathbb R^p$. Su verosimilitud es

$$
L(\theta,\sigma;y)=\prod_{i=1}^n\frac{1}{\sigma\sqrt{2\pi}}\exp\Big(-\frac{(y_i-f(x_i;\theta))^2}{2\sigma^2}\Big),\tag{10.1}
$$

y la posterior es $\pi(\theta,\sigma\mid y)\propto\pi(\theta,\sigma)\,L(\theta,\sigma;y)$.

La degradación pide la **curva logística de tres parámetros** (*three-parameter logistic curve*):

$$
f(c;K,m,s)=\frac{K}{1+e^{-(c-m)/s}},\tag{10.2}
$$

donde $c$ son los ciclos, $K$ es el **techo** (la pérdida a la que tiende), $m$ el **punto medio** (el ciclo en que la pérdida llega a $K/2$) y $s$ la **escala** (cuántos ciclos tarda en subir: la pendiente en $m$ es $K/(4s)$). Es lineal en $K$, pero no en $m$ ni en $s$. Por mínimos cuadrados no lineales, los 16 puntos dan $\hat K=24{,}87$ %, $\hat m=794{,}7$ ciclos, $\hat s=177{,}4$ ciclos y $\hat\sigma=0{,}504$.

Un contraejemplo útil: $f(x;a,b)=a\,e^{bx}$ parece no lineal en los dos, pero para cada $b$ fijo es lineal en $a$, así que el mejor $a$ tiene fórmula, $a(b)=\sum y_ie^{bx_i}/\sum e^{2bx_i}$. Lo que no tiene despeje es la ecuación de $b$. Ese es el caso típico: algunos parámetros entran de forma lineal y otros no, y basta uno de los segundos para que no haya fórmula cerrada.

*Diagrama: **La degradación y sus tres parámetros.** Los 16 puntos de capacidad perdida contra los ciclos y la curva [(10.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-logis3) ajustada. La línea discontinua horizontal es el techo $K=24{,}87$; la vertical, el punto medio $m=795$, donde la curva vale $K/2$; la recta punteada es la tangente en $m$, de pendiente $K/(4s)$, y los puntos $m\pm s$ marcan dónde la curva pasa del 27 % al 73 % del techo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-1))

**Definición 10.3** (modelo lineal generalizado). Un **modelo lineal generalizado** (*generalized linear model*, GLM) tiene tres piezas: cada $y_i$ sigue una distribución de la familia exponencial con media $\mu_i$; un **predictor lineal** (*linear predictor*) $\eta_i=x_i^\top\beta$; y una **función de enlace** (*link function*) $g$ con $g(\mu_i)=\eta_i$. El enlace es **canónico** si $\eta_i$ es el parámetro natural, es decir, si la densidad se escribe $p(y_i\mid\eta_i)=h(y_i)\exp\{y_i\eta_i-b(\eta_i)\}$.

La familia exponencial y su parámetro natural están en [Inferencia, cap. 4](https://aaramirez.github.io/mate-inferencia/04-suficiencia-y-familia-exponencial.html). Para la **regresión logística** (*logistic regression*), $y_i\in\{0,1\}$, $\mu_i=p_i$, el enlace canónico es el logit, $\eta_i=\log\frac{p_i}{1-p_i}$, y $b(\eta)=\log(1+e^\eta)$. Para la **regresión de Poisson** (*Poisson regression*), $y_i\in\{0,1,2,\dots\}$, $\mu_i=\lambda_i$, el enlace canónico es el logaritmo y $b(\eta)=e^\eta$. En los dos casos la log-verosimilitud es

$$
\ell(\beta)=\sum_{i=1}^n\big[y_i\,x_i^\top\beta-b(x_i^\top\beta)\big]+\text{cte}.\tag{10.3}
$$

*Diagrama: **Anatomía de un GLM.** Dos filas con las mismas tres cajas: el predictor lineal $\eta=\alpha+\beta x$, que puede valer cualquier real; el enlace inverso, que lo lleva a la escala de la media (la inversa del logit da una probabilidad entre 0 y 1; la exponencial, una tasa positiva); y la distribución de $y$ (Bernoulli o Poisson). La previa va sobre $\alpha$ y $\beta$, en la escala de $\eta$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-2))

> **Laboratorio interactivo: Superficie de verosimilitud: mueve los dos parámetros de una curva exponencial y mira el punto recorrer un mapa de calor sin fórmula cerrada para su máximo**
>
> El laboratorio ajusta $y=a\,e^{b\,c/100}$ a los ocho primeros puntos de la degradación (de 0 a 700 ciclos). Mueve $a$ y $b$, o toca el mapa: el punto recorre la suma de cuadrados del error, que con $\sigma$ perfilada es la log-verosimilitud al revés, y abajo se dibuja la curva. La línea punteada es el mejor $a$ para cada $b$, que sí tiene fórmula. «Buscar el máximo» corre Gauss-Newton desde tu punto y dibuja su camino hasta $(0{,}4486;\ 0{,}4337)$, con suma de cuadrados $2{,}4235$. Mira la forma del valle: largo y curvo, porque subir $a$ se compensa bajando $b$.
>
> Datos: la capacidad perdida en los ciclos 0, 100, …, 700 (los ocho primeros de la degradación). Modelo y = a·e^(b·c/100) + error normal. Con σ perfilada, la log-verosimilitud es −(n/2)·log(SCE/n): el mapa de la SCE es el de la verosimilitud al revés. Toca o arrastra el mapa para mover el punto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-3

## Por qué aquí no hay fórmula cerrada y hace falta MCMC

En el modelo lineal normal, la log-verosimilitud es cuadrática en $\beta$ y, con previa normal, la posterior también: completar el cuadrado da su media y su covarianza. En [(10.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-lglm) el término $b(x_i^\top\beta)$ no es cuadrático, así que la log-posterior tampoco lo es, y su constante de normalización

$$
m(y)=\int_{\mathbb R^p}\exp\Big\{\sum_i\big[y_ix_i^\top\beta-b(x_i^\top\beta)\big]\Big\}\,\pi(\beta)\,d\beta
$$

no se reduce a ninguna integral conocida. Sin $m(y)$ no hay medias, cuantiles ni probabilidades posteriores por fórmula. Lo que sí hay es la log-posterior sin la constante, que se evalúa en cualquier punto; con eso alcanza para una malla o para un muestreador, que solo usan cocientes de la posterior.

Una malla con $k$ puntos por eje cuesta $k^p$ evaluaciones: con $k=200$ son 40 000 para la logística del banco ($p=2$), pero $3{,}2\cdot10^{11}$ para un modelo de cinco parámetros. Por eso la malla queda para una o dos dimensiones, la aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html) para posteriores casi normales, y el resto es **MCMC** (*Markov chain Monte Carlo*, Monte Carlo por cadenas de Markov) del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html): hoy, **NUTS** (*No-U-Turn Sampler*, el muestreador hamiltoniano que ajusta solo la longitud de sus trayectorias) en Stan, PyMC o Bambi. La construcción de los algoritmos está en [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html).

Sin fórmula cerrada, ¿al menos sabemos que la posterior tiene una sola cima? En los GLM con enlace canónico y previa normal, sí.

**Teorema 10.4** (la log-posterior de un GLM canónico con previa normal es estrictamente cóncava). En un GLM con enlace canónico, con $b$ dos veces derivable y $b''>0$, y previa $\beta\sim N(m_0,\Sigma_0)$, la log-posterior $\log\pi(\beta\mid y)$ es estrictamente cóncava en $\mathbb R^p$. En consecuencia, tiene a lo sumo un máximo, el **MAP** (*maximum a posteriori*, la moda posterior); si existe, es el único punto crítico, y los conjuntos $\{\beta:\pi(\beta\mid y)\ge c\}$ son convexos.

La idea: la parte de la verosimilitud tiene hessiana semidefinida negativa porque $b''$ es una varianza, y la previa le suma una matriz definida negativa.

**Demostración · [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava).** Por [(10.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-lglm), $\log\pi(\beta\mid y)=\sum_i[y_ix_i^\top\beta-b(x_i^\top\beta)]-\tfrac12(\beta-m_0)^\top\Sigma_0^{-1}(\beta-m_0)+\text{cte}$. El gradiente es $\sum_i(y_i-b'(x_i^\top\beta))x_i-\Sigma_0^{-1}(\beta-m_0)$ y la hessiana,

$$
H(\beta)=-\sum_{i=1}^nb''(x_i^\top\beta)\,x_ix_i^\top-\Sigma_0^{-1}.
$$

Para $v\ne0$, $v^\top Hv=-\sum_ib''(x_i^\top\beta)(x_i^\top v)^2-v^\top\Sigma_0^{-1}v$. El primer término es $\le0$ porque $b''>0$, y el segundo es $<0$ porque $\Sigma_0^{-1}$ es definida positiva. Así $H(\beta)$ es definida negativa en todo $\beta$ y la función es estrictamente cóncava. Si $\beta_1\ne\beta_2$ fueran dos máximos, en el punto medio la función valdría estrictamente más que en ellos, absurdo. Un punto crítico de una función cóncava y derivable es un máximo global, así que es único. Por último, si $\pi(\beta_1\mid y)\ge c$ y $\pi(\beta_2\mid y)\ge c$, la concavidad del logaritmo de la posterior da $\log\pi(t\beta_1+(1-t)\beta_2\mid y)\ge\log c$. En la logística, $b''(\eta)=p(1-p)$; en la Poisson, $b''(\eta)=e^\eta=\lambda$. $\blacksquare$

∎

El teorema no da la posterior, pero dice que no hay trampas: una sola cima y sin islas. Los muestreadores lo agradecen. La curva de degradación no es un GLM y no tiene esa garantía: allí $K$ y $m$ pueden compensarse, como se ve abajo.

**Ejemplo 10.5** (la logística del banco en una malla). Con $x=(T-50)/10$ (temperatura centrada en 50 °C y en decenas de grado), el modelo es $\operatorname{logit}p_i=\alpha+\beta x_i$, con previas $\alpha,\beta\sim N(0;\,2{,}5^2)$ independientes. En una malla de $601\times751$ puntos, la posterior da $E(\alpha\mid y)=-1{,}300$, 95 % $(-2{,}51;\,-0{,}27)$, y $E(\beta\mid y)=3{,}367$, 95 % $(1{,}97;\,5{,}20)$, con correlación $-0{,}52$. La máxima verosimilitud era $(-1{,}401;\,3{,}496)$: la previa acerca un poco los coeficientes a cero. La **temperatura del 50 %**, $T_{50}=50-10\alpha/\beta$, es una función de los dos parámetros, y su posterior sale de la misma malla: media 53,88 °C, 95 % (50,95; 56,86). Por cada 10 °C, los momios de falla se multiplican por $e^{\beta}$, que vale $e^{3{,}37}\approx29$ en la media posterior.

*Diagrama: **Del modelo a la posterior sin fórmula cerrada.** Se escribe la log-posterior sin la constante; si hay uno o dos parámetros, una malla fina; si hay más, MCMC (NUTS). Después, el diagnóstico: $\hat R\le1{,}01$ (R-hat, el diagnóstico de convergencia entre cadenas), tamaño efectivo alto y cero divergencias. Si falla, se reparametriza y se vuelve a muestrear; si pasa, comprobación predictiva posterior ([cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html)) y decisión.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-4))

**Ejemplo 10.6** (la curva de degradación con Metropolis). Con previas $K\sim N(30;\,10^2)$ restringida a $K>0$, $m\sim N(800;\,400^2)$, $\log s\sim N(\log200;\,0{,}5^2)$ y $\sigma$ seminormal de escala 2, la posterior tiene cuatro parámetros: ya no conviene la malla. Un Metropolis de paseo aleatorio en $(K,m,\log s,\log\sigma)$ con 60 000 iteraciones y semilla 2026 da techo $K$ 24,92 (24,12; 25,78), punto medio 796 (774; 819) ciclos, escala 178 (161; 196) y $\sigma$ 0,56. Muestrear $\log s$ y $\log\sigma$ en lugar de $s$ y $\sigma$ evita proponer valores negativos; la densidad de $\log\sigma$ lleva el jacobiano $\sigma$, como en el [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html). La banda creíble del 95 % de la curva mide 1,34 puntos a 1500 ciclos.

> **Laboratorio interactivo: Curva de crecimiento logístico: mira la nube de curvas posteriores y cómo se ensancha donde no hay datos**
>
> El laboratorio muestrea la posterior de [(10.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-logis3) con Metropolis por componentes (semilla 2026, 24 000 iteraciones) y dibuja una nube de curvas y su banda del 95 % hasta 2500 ciclos. Con «Datos hasta el ciclo» quitas los puntos del final. Con los 16 puntos, la banda es angosta hasta 1500 ciclos y apenas se abre después. «Solo hasta 700 ciclos» deja los datos antes del punto medio: la nube se abre en abanico, el techo va de unos 16 a unos 46 % y lo que queda de él lo pone la previa. Compara el ancho de la banda a 2000 ciclos en los dos casos.
>
> Modelo: pérdida = K/(1 + e^(−(c − m)/s)) + ruido N(0, σ²). Previas: K ~ N(30; 10²) con K > 0, m ~ N(800; 400²), log s ~ N(log 200; 0,5²), σ seminormal de escala 2. Metropolis por componentes con pasos que se ajustan en el calentamiento: 24 000 iteraciones, se descartan 6000.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-1

*Diagrama: **Dos nubes de curvas posteriores.** Cuarenta curvas de la posterior de la degradación, de 0 a 2000 ciclos. Con los 16 puntos, casi se superponen; la banda a 1500 ciclos mide 1,3 puntos. Con los ocho puntos hasta 700 ciclos, el abanico se abre después de los datos y la banda a 1500 ciclos mide unos 26 puntos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-5))

## Regresión logística y de Poisson bayesianas

**Definición 10.7** (regresión logística y de Poisson bayesianas). La **regresión logística bayesiana** es $y_i\mid\beta\sim\text{Bernoulli}(p_i)$ con $\operatorname{logit}p_i=x_i^\top\beta$ y una previa $\pi(\beta)$. La **regresión de Poisson bayesiana** es $y_i\mid\beta\sim\text{Poisson}(\lambda_i)$ con $\log\lambda_i=x_i^\top\beta+\log t_i$, donde $t_i$ es la **exposición** (*exposure*, el tiempo o el número de unidades observadas) y $\log t_i$ es el **término de compensación** (*offset*), con coeficiente fijo en 1.

Un coeficiente de la logística se lee en momios (*odds*): sumar 1 a $x_j$ multiplica los momios $p/(1-p)$ por $e^{\beta_j}$. En la Poisson se lee en tasas: multiplica $\lambda$ por $e^{\beta_j}$. La previa vive en esa escala, y una normal muy ancha no es «neutral»: $\beta\sim N(0;\,100^2)$ pone casi toda la probabilidad en curvas que saltan de 0 a 1, como vio el [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html). Por eso se usan **previas débilmente informativas** (*weakly informative priors*) como $N(0;\,2{,}5^2)$ sobre covariables centradas y escaladas, en la línea de Gelman y coautores (2008); rstanarm usa por omisión normales de escala 2,5 ajustadas a la escala de cada covariable.

La banda creíble de la probabilidad predicha se arma curva por curva: para cada muestra $(\alpha^{(s)},\beta^{(s)})$ se calcula $p^{(s)}(T)=\operatorname{logit}^{-1}(\alpha^{(s)}+\beta^{(s)}(T-50)/10)$ y, en cada $T$, se toman los cuantiles 2,5 % y 97,5 %. En el banco mide 0,07 a 40 °C, **0,45 a 54 °C** y 0,007 a 80 °C. Es más ancha donde la curva sube, no donde faltan datos: a 80 °C no hay ninguna celda, pero cualquier curva plausible ya llegó a 1. La incertidumbre está en dónde sube la curva y con qué pendiente, y eso se nota en el tramo de subida.

*Diagrama: **El banco y su banda creíble.** La proporción de celdas que fallaron en cada temperatura probada (de 0/6 a 30 °C a 5/5 a 70 °C), la probabilidad media posterior y su banda del 95 % de 20 a 90 °C. Las rayas marcan el ancho de la banda a 40, 54 y 80 °C: 0,07, 0,45 y 0,007. La línea vertical es $T_{50}\approx53{,}9$ °C.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-3))

### Práctica (en la terminal): Una regresión logística bayesiana con Bambi (o con brms en R) y su banda creíble

Vas a ajustar la logística del banco con Bambi, que escribe el modelo con una fórmula como R y lo muestrea con PyMC, y a graficar la probabilidad predicha con su banda. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Instala Bambi (trae PyMC y ArviZ, que ya tienes):

```
python -m pip install bambi
```

2. Guarda este programa como `logistica_banco.py` en la carpeta.

```
"""Regresión logística bayesiana de las 60 celdas del banco, con Bambi.

Uso: python logistica_banco.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import time

import arviz as az
import bambi as bmb
import matplotlib.pyplot as plt
import numpy as np
from celdas import cargar

d = cargar("banco")
d["x"] = (d["temperatura"] - 50) / 10          # temperatura centrada en 50 °C, en decenas de grados
previas = {"Intercept": bmb.Prior("Normal", mu=0, sigma=2.5),
           "x": bmb.Prior("Normal", mu=0, sigma=2.5)}
modelo = bmb.Model("falla ~ x", d, family="bernoulli", priors=previas)
print(modelo)

t0 = time.time()
post = modelo.fit(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026)
print(f"muestreo: {time.time() - t0:.0f} s")
print(az.summary(post, var_names=["Intercept", "x"]))

a = post.posterior["Intercept"].values.ravel()
b = post.posterior["x"].values.ravel()
t50 = 50 - 10 * a / b
print("temperatura del 50 %:", np.round(np.mean(t50), 2), np.round(np.quantile(t50, [0.025, 0.975]), 2))

T = np.arange(20, 91)
p = 1 / (1 + np.exp(-(a[:, None] + b[:, None] * (T - 50) / 10)))   # una curva por muestra
media, lo, hi = p.mean(0), np.quantile(p, 0.025, 0), np.quantile(p, 0.975, 0)
for t in [40, 50, 54, 60, 80]:
    i = t - 20
    print(f"P(falla) a {t} °C: {media[i]:.3f}  banda 95 % ({lo[i]:.3f}; {hi[i]:.3f})  ancho {hi[i] - lo[i]:.3f}")

plt.fill_between(T, lo, hi, alpha=0.3, label="banda creíble del 95 %")
plt.plot(T, media, label="probabilidad media posterior")
plt.scatter(d["temperatura"], d["falla"], s=14, color="k", alpha=0.6, label="celdas del banco")
plt.axvspan(30, 70, color="0.9", zorder=0, label="rango probado")
plt.xlabel("temperatura (°C)")
plt.ylabel("P(falla)")
plt.legend()
plt.title("Logística bayesiana: la banda es más ancha donde la curva sube")
plt.savefig("logistica_banco.png", dpi=120)
plt.show()
```

3. Ejecútalo:

```
python logistica_banco.py
```

4. En R (opcional), con brms, que escribe el modelo en Stan y lo compila. brms y rstan **no** corren en webR, porque necesitan un compilador de C++: hace falta R instalado con su cadena de compilación (Rtools en Windows). Guárdalo como `logistica_banco.R` y córrelo con `Rscript logistica_banco.R`:

```
library(brms)
d <- read.csv("banco.csv")
d$x <- (d$temperatura - 50) / 10
previas <- prior(normal(0, 2.5), class = "b")          # para Intercept y x
fit <- brm(falla ~ 0 + Intercept + x, data = d, family = bernoulli(),
           prior = previas, chains = 4, iter = 2000, warmup = 1000, seed = 2026)
summary(fit)
nuevas <- data.frame(temperatura = 20:90)
nuevas$x <- (nuevas$temperatura - 50) / 10
p <- fitted(fit, newdata = nuevas)                    # Estimate, Q2.5 y Q97.5 de P(falla)
plot(nuevas$temperatura, p[, "Estimate"], type = "l", ylim = c(0, 1),
     xlab = "temperatura (°C)", ylab = "P(falla)")
lines(nuevas$temperatura, p[, "Q2.5"], lty = 2)
lines(nuevas$temperatura, p[, "Q97.5"], lty = 2)
points(d$temperatura, d$falla)
```

**Qué observar:** `az.summary` da para `Intercept` media $-1{,}31$ y desviación 0,57, y para `x` media 3,37 y desviación 0,82, con $\hat R=1{,}00$ y unos 1800 de tamaño efectivo; son las cifras de la malla del texto, con error de Monte Carlo (ArviZ muestra por omisión intervalos del 89 %). La temperatura del 50 % sale 53,9 °C, entre 50,9 y 56,9. La banda mide 0,065 de ancho a 40 °C, 0,364 a 50 °C, **0,452 a 54 °C**, 0,282 a 60 °C y 0,006 a 80 °C: es más ancha donde la curva sube, porque ahí un cambio chico en la pendiente o en el punto medio mueve mucho la probabilidad; en los extremos, todas las curvas plausibles coinciden en 0 o en 1, aunque a 80 °C no haya datos.

**Observación 10.8** (PyMC en Windows). En Windows sin compilador de C, PyTensor (el motor de cálculo de PyMC) avisa que usa su versión en Python puro («g++ not available»): funciona, solo más lento. En la máquina en que se probó esta práctica, las cuatro cadenas de 2000 iteraciones tardaron unos 8 segundos en total.

**Ejemplo 10.9** (la regresión de Poisson de las fallas por día). Datos simulados (semilla 2026): doce días con la temperatura del cuarto de formación entre 18 y 40 °C, de 2 en 2, y sus fallas, **0, 1, 1, 2, 1, 6, 1, 2, 1, 2, 3, 8**, generadas con $\log\lambda=0{,}7+0{,}7(T-29)/10$. Con $\log\lambda_i=\alpha+\beta(T_i-29)/10$, $\alpha\sim N(0;\,1{,}5^2)$ y $\beta\sim N(0;\,1)$, la malla da $E(\beta\mid y)=0{,}801$, 95 % (0,246; 1,380): por cada 10 °C la tasa se multiplica por $e^\beta$, entre 1,28 y 3,98. La tasa a 40 °C es 4,84 fallas por día (2,57; 7,95) y, extrapolada a 45 °C, 7,52 (3,03; 15,03).

*Diagrama: **La Poisson en la escala del conteo.** Los doce días con sus conteos, la tasa media posterior $\lambda(T)$ y su banda del 95 %; la línea discontinua es la tasa verdadera de la simulación. A la derecha de 40 °C, sin datos, la banda se abre: a 45 °C va de unas 3 a unas 15 fallas por día.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-6))

> **Laboratorio interactivo: Regresión de Poisson: arrastra los conteos observados y mira la tasa posterior y su banda en la escala del conteo**
>
> Los doce puntos son los días del ejemplo, y cada uno se arrastra hacia arriba o hacia abajo (también con el dedo). La posterior se recalcula en una malla de 81 × 81 centrada en su moda, y la gráfica dibuja la tasa media y su banda del 95 % de 15 a 46 °C; la casilla agrega la banda predictiva de los conteos de un día nuevo, más ancha porque suma el azar de la Poisson. Sube el conteo del día de 40 °C y mira cuánto se levanta la banda a 45 °C. «Todos los días con 2 fallas» quita la relación con la temperatura: la pendiente se centra en cero.
>
> Modelo: fallas ~ Poisson(λ), log λ = α + β·(T − 29)/10, con α ~ N(0; 1,5²) y β ~ N(0; 1²). La posterior se calcula en una malla de 81 × 81 centrada en su moda. Arrastra un punto (o toca su columna) para cambiar el conteo de ese día.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-4

## Identificabilidad y posteriores con crestas

**Definición 10.10** (identificabilidad). Un modelo $\{p(y\mid\theta):\theta\in\Theta\}$ es **identificable** (*identifiable*) si $\theta_1\ne\theta_2$ implica $p(\cdot\mid\theta_1)\ne p(\cdot\mid\theta_2)$: parámetros distintos dan distribuciones distintas de los datos.

El ejemplo más simple de lo contrario: $y_i=a\,b\,x_i+\varepsilon_i$. Solo el producto $ab$ cambia la distribución de $y$; todos los pares con el mismo producto dan la misma verosimilitud, que forma una cresta en forma de hipérbola. Un ejemplo menos obvio es la logística de tres parámetros con datos que terminan antes del punto medio: no son exactamente iguales las curvas con techos distintos, pero sí casi iguales en el tramo observado. A eso se le llama **identificabilidad débil** (*weak identifiability*).

**Proposición 10.11** (lo que los datos no ven, lo decide la previa). Sea $\theta=(\phi,\psi)$ y supón que la verosimilitud depende de $\theta$ solo a través de $\phi$: $p(y\mid\phi,\psi)=p(y\mid\phi)$. Entonces $\pi(\psi\mid\phi,y)=\pi(\psi\mid\phi)$: la posterior condicional de $\psi$ es la previa condicional, para cualquier cantidad de datos.

**Demostración · [Proposición 10.11](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-cresta).** Por Bayes, $\pi(\phi,\psi\mid y)=\pi(\phi,\psi)\,p(y\mid\phi)/m(y)$. La marginal de $\phi$ es $\pi(\phi\mid y)=\int\pi(\phi,\psi\mid y)\,d\psi=p(y\mid\phi)\,\pi(\phi)/m(y)$, porque $\int\pi(\phi,\psi)\,d\psi=\pi(\phi)$. Dividiendo, $\pi(\psi\mid\phi,y)=\pi(\phi,\psi)/\pi(\phi)=\pi(\psi\mid\phi)$. En $y=abx$, con $\phi=ab$ y $\psi=a$ (para $a\neq0$ el cambio de variables es biyectivo), los datos fijan $ab$ y la posición a lo largo de la hipérbola la reparte la previa. $\blacksquare$

∎

Dos consecuencias. Con una previa propia, la posterior de un modelo no identificable es propia y se puede muestrear, pero lo que dice de $\psi$ es la previa; no es un error que haya que esconder, es una pregunta que estos datos no contestan. Y con una previa plana sobre $\psi$ la posterior es impropia, y un muestreador caminaría para siempre por la cresta.

*Diagrama: **Un modelo no identificable.** En el plano $(a,b)$, la verosimilitud de $y=abx+\varepsilon$ es una cresta en la hipérbola $ab=2$. Los círculos discontinuos son la previa $N(0,1)$ en $a$ y en $b$; la posterior queda en los trozos de la hipérbola más cercanos al origen. A través de la cresta mandan los datos; a lo largo, la previa.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-8))

La **separación perfecta** es un caso extremo, propio de la logística.

**Definición 10.12** (separación perfecta). Los datos de una logística tienen **separación perfecta** (*complete separation*) si existe $\beta^*$ con $x_i^\top\beta^*>0$ para todo $i$ con $y_i=1$ y $x_i^\top\beta^*<0$ para todo $i$ con $y_i=0$: un hiperplano deja las fallas de un lado y las no fallas del otro.

**Proposición 10.13** (separación: sin máximo, posterior impropia con previa plana, propia con previa propia). Con separación perfecta: (a) la verosimilitud de la logística no alcanza su supremo, que es 1, así que el estimador de máxima verosimilitud no existe; (b) con previa plana, $\int L(\beta)\,d\beta=\infty$ y la posterior es impropia; (c) con cualquier previa propia, la posterior es propia.

**Demostración · [Proposición 10.13](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-sep).** (a) Sea $\delta=\min_i|x_i^\top\beta^*|>0$. Para $t>0$, cada factor de $L(t\beta^*)$ vale $\operatorname{logit}^{-1}(t\,x_i^\top\beta^*)$ si $y_i=1$ o $1-\operatorname{logit}^{-1}(t\,x_i^\top\beta^*)$ si $y_i=0$, y en los dos casos es al menos $\operatorname{logit}^{-1}(t\delta)$, que tiende a 1. Así $\sup L=1$, pero $L(\beta)<1$ en todo $\beta$ porque cada factor es menor que 1: el supremo no se alcanza. (b) Sea $R=\max_i\|x_i\|$ y considera el cilindro $C=\{t\beta^*+u:\ t\ge1,\ \|u\|\le\delta/(2R)\}$, de volumen infinito. En $C$, $|x_i^\top u|\le\delta/2$, así que $x_i^\top(t\beta^*+u)$ tiene el signo correcto con valor absoluto al menos $t\delta-\delta/2\ge\delta/2$. Entonces $L\ge[\operatorname{logit}^{-1}(\delta/2)]^n>0$ en $C$ y $\int L\ge[\operatorname{logit}^{-1}(\delta/2)]^n\operatorname{vol}(C)=\infty$. (c) Como $0<L\le1$, $0<\int L(\beta)\pi(\beta)\,d\beta\le\int\pi=1$, y la posterior $L\pi/\int L\pi$ es una densidad. $\blacksquare$

∎

**Ejemplo 10.14** (once celdas separadas). Cinco celdas no fallan a 40, 42, 44, 46 y 48 °C; seis fallan a 50, 52, 54, 56, 58 y 52 °C. Una temperatura de 49 °C las separa. Un ajuste por máxima verosimilitud se detiene donde el optimizador se cansa ($\hat\beta\approx108$ por 10 °C, con log-verosimilitud $-0{,}00004$) y su error estándar es enorme. Con $\alpha,\beta\sim N(0;\,s^2)$, la malla da para $\beta$: con $s=1$, media 1,56 (0,05; 3,15); con $s=2{,}5$, media 4,24 (1,30; 7,70); con $s=10$, media 14,3 (4,5; 28,0). Con previa plana, en una malla que llega a $\beta=120$ la media sale 80 y se pega al borde: si la malla llegara a 1000, sería mayor. Cuando los datos se separan, el valor de $\beta$ lo pone la previa, y eso hay que decirlo.

*Diagrama: **Separación perfecta.** A la izquierda, las once celdas con la recta de 49 °C que las separa. A la derecha, en función de $\beta$, la log-verosimilitud perfilada sube hacia 0 sin máximo; las posteriores con previa $N(0;\,2{,}5^2)$ y $N(0;\,10^2)$ tienen su pico cerca de 4 y de 12.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-9))

> **Laboratorio interactivo: Contraejemplo de separación perfecta: en una logística, mueve un punto hasta separar las clases y mira la posterior del coeficiente desbocarse hasta que la previa la contiene**
>
> Diez celdas fijas (cinco no fallan de 40 a 48 °C y cinco fallan de 50 a 58 °C) y una celda que falla, cuya temperatura mueves con el deslizador o arrastrándola. Abajo, la posterior marginal de $\beta$ en una malla hasta 120 y el perfil de la verosimilitud. Mientras la celda móvil esté por debajo de 48 °C, las clases se solapan y el perfil tiene pico. Llévala más allá: el perfil sube sin parar, y con previa plana la posterior se amontona contra el borde de la malla. Cambia a $N(0;\,2{,}5^2)$ y mira cómo la previa la contiene.
>
> Modelo: logit P(falla) = α + β·(T − 50)/10. La posterior se calcula en una malla de α entre −30 y 30 y β entre −5 y 120. Si la celda móvil queda a más de 48 °C, una temperatura separa las que fallan de las que no: es la separación perfecta. Arrastra también la celda en la gráfica de arriba.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-5

## Reparametrizar para que el muestreador funcione

Una **reparametrización** (*reparameterization*) cambia las coordenadas en que se describe el mismo modelo: $\phi=g(\theta)$ con $g$ biyectiva. La posterior no cambia; cambia su forma en los ejes en que camina el muestreador. Si se pone la previa sobre $\theta$ y se muestrea $\phi$, la densidad de $\phi$ lleva el **jacobiano** (*Jacobian*) $|\det Dg^{-1}(\phi)|$, por el cambio de variables del [cap. 3](https://aaramirez.github.io/mate-estadistica-bayesiana/03-elegir-la-previa.html); si $g$ es lineal, el jacobiano es constante y no importa.

En el banco, la parametrización sin centrar $\operatorname{logit}p=a+bT$ y la centrada $\alpha+\beta(T-50)/10$ se relacionan por $\alpha=a+50b$ y $\beta=10b$, una transformación lineal. Las dos describen las mismas curvas, pero en $(a,b)$ la posterior es una cresta con correlación $-0{,}994$, y en $(\alpha,\beta)$, una elipse con correlación $-0{,}52$. La razón es geométrica: con $T$ entre 30 y 70, la ordenada al origen $a$ es el logit a 0 °C, muy lejos de los datos, y cualquier cambio de pendiente la arrastra.

**Proposición 10.15** (centrar en la media ponderada quita la correlación de la información de Fisher). En una logística con ordenada al origen y una covariable, $\eta_i=\alpha+\beta(x_i-c)$, la matriz de información observada en $(\alpha,\beta)$ es

$$
I=\sum_iw_i\begin{pmatrix}1 & x_i-c\\ x_i-c & (x_i-c)^2\end{pmatrix},\qquad w_i=p_i(1-p_i),
$$

y es diagonal si y solo si $c=\sum_iw_ix_i/\sum_iw_i$.

**Demostración · [Proposición 10.15](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-centrar).** Por la demostración de [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava), sin la previa, la hessiana de la log-verosimilitud es $-\sum_ib''(\eta_i)z_iz_i^\top$ con $z_i=(1,\ x_i-c)^\top$ y $b''(\eta_i)=p_i(1-p_i)=w_i$; la información es su opuesta, que es la matriz del enunciado. Su término fuera de la diagonal es $\sum_iw_i(x_i-c)=\sum_iw_ix_i-c\sum_iw_i$, que se anula si y solo si $c$ es la media ponderada. $\blacksquare$

∎

Por la aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html), la covarianza posterior es aproximadamente la inversa de la información más la precisión de la previa; con información diagonal, la correlación posterior es casi nula. Las celdas que más pesan son las de $p$ cerca de 0,5, de 50 a 58 °C: la media ponderada queda cerca de 54 °C. Centrar en 50 ya baja la correlación de $-0{,}994$ a $-0{,}52$.

*Diagrama: **La misma posterior en dos parametrizaciones.** Las regiones del 50 % y del 95 % de la posterior del banco. A la izquierda, en $(a,b)$ sin centrar, una aguja diagonal con correlación $-0{,}994$; a la derecha, en $(\alpha,\beta)$ centrada, una elipse con correlación $-0{,}52$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-7))

> **Laboratorio interactivo: Una posterior con cresta: cambia la parametrización y mira cómo mejora la mezcla de la cadena**
>
> El laboratorio corre 4000 iteraciones de un Metropolis de paseo aleatorio con una propuesta redonda de tamaño $h$ sobre la posterior del banco, en la parametrización que elijas. Arriba ves la posterior y los primeros 400 pasos de la cadena; abajo, la traza de la pendiente por grado. La lectura da la aceptación, la autocorrelación de un paso y el **tamaño efectivo de muestra** (ESS, *effective sample size*) de la pendiente. Busca el mejor $h$ en la parametrización sin centrar y compáralo con el de la centrada: la cresta obliga a pasos tan cortos que la cadena casi no avanza.
>
> La posterior es la misma en las dos parametrizaciones (α = a + 50b, β = 10b; las previas son N(0; 2,5²) sobre α y β). Solo cambian los ejes en que camina el muestreador: la propuesta es una normal redonda de desviación h en cada coordenada.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-lab-2

Otras reparametrizaciones con el mismo espíritu: escribir la logística como $\beta(T-T_{50})/10$, con $T_{50}$ como parámetro, para poner la previa donde se entiende; la **descomposición QR** (*QR decomposition*) de la matriz de diseño, que Stan recomienda cuando hay varias covariables correlacionadas; los logaritmos de los parámetros positivos; y, en los modelos jerárquicos del [cap. 11](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html), la parametrización no centrada. Ninguna cambia el modelo; todas cambian lo que el muestreador tiene que recorrer.

*Diagrama: **Qué hacer si el muestreador avisa.** Ante divergencias, $\hat R>1{,}01$ o un ESS bajo: primero centrar y escalar las covariables; después mirar el gráfico de pares. Una cresta recta pide reparametrizar (punto medio y pendiente, QR); un embudo, la parametrización no centrada; una cresta sin fin, revisar la identificabilidad y la previa. Se vuelve a muestrear y a diagnosticar. Solo al final se sube `target_accept`, que acorta el paso y alarga el cálculo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#10-diagrama-10))

> **En la práctica.** **Curvas, conteos y fallas en la industria.** Las curvas dosis-respuesta de la toxicología (la dosis letal media, la $T_{50}$ de este capítulo con otra variable) y las de crecimiento de la biología se ajustan con modelos no lineales bayesianos en Stan, `brms` o PyMC; la farmacometría usa el mismo esquema con ecuaciones diferenciales. En confiabilidad, las **pruebas aceleradas** (*accelerated life testing*) calientan componentes, como el banco de la fábrica, y extrapolan a la temperatura de uso con modelos de Arrhenius; los fabricantes de baterías combinan esos ensayos con previas de la experiencia para estimar la vida útil, y los modelos de degradación alimentan el mantenimiento predictivo. Las aseguradoras modelan la frecuencia de siniestros con regresiones de Poisson con exposición. En Python, Bambi escribe `bmb.Model("falla ~ x", d, family="bernoulli")` y `family="poisson"`; en R, `brms` y `rstanarm` hacen lo mismo sobre Stan. Las pruebas A/B bayesianas con covariables son logísticas como estas.

## Ejercicios

**Ejercicio 10.1** ★☆☆. En la curva [(10.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#eq:bay10-logis3), calcula $f(m)$, $f(m+s)/K$ y la pendiente $f'(m)$.

**Pista.** $f'(c)=\frac{K}{s}\,u(1-u)$ con $u=1/(1+e^{-(c-m)/s})$.

**Solución.** $f(m)=K/2$; $f(m+s)/K=1/(1+e^{-1})=0{,}731$; $f'(m)=\frac Ks\cdot\frac12\cdot\frac12=K/(4s)$. Con $K=24{,}87$ y $s=177{,}4$, la pendiente es 0,035 puntos por ciclo, unos 3,5 puntos cada 100 ciclos.

**Ejercicio 10.2** ★☆☆. Con la media posterior $\beta=3{,}37$ por 10 °C, ¿por cuánto se multiplican los momios de falla al pasar de 50 a 55 °C? Si a 50 °C la probabilidad es 0,23, ¿cuál es a 55 °C, con esa pendiente?

**Pista.** 5 °C son media decena: el factor es $e^{3{,}37/2}$.

**Solución.** $e^{1{,}685}=5{,}39$. Los momios a 50 °C son $0{,}23/0{,}77=0{,}299$; a 55 °C, $0{,}299\cdot5{,}39=1{,}61$, y la probabilidad es $1{,}61/2{,}61=0{,}62$.

**Ejercicio 10.3** ★★☆. Demuestra que en la regresión de Poisson con enlace logarítmico y previa $\beta\sim N(0,\tau^2I)$, el MAP satisface $\sum_i(y_i-\lambda_i)x_i=\beta/\tau^2$, y explica qué ecuación queda con $\tau\to\infty$.

**Pista.** Iguala a cero el gradiente de la demostración de [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava) con $b'(\eta)=e^\eta$.

**Solución.** El gradiente es $\sum_i(y_i-e^{x_i^\top\beta})x_i-\beta/\tau^2$; igualarlo a cero da la ecuación. Con $\tau\to\infty$ queda $\sum_i(y_i-\lambda_i)x_i=0$, la ecuación de verosimilitud de la Poisson: si hay ordenada al origen, la suma de los $\lambda_i$ ajustados iguala a la suma de los conteos.

**Ejercicio 10.4** ★★☆. Calcula la hessiana de la log-verosimilitud de $y_i=a\,b\,x_i+\varepsilon_i$ (con $\sigma$ conocida) en un punto con $\sum(y_i-abx_i)x_i=0$, y muestra que es singular.

**Pista.** La verosimilitud depende de $(a,b)$ solo a través de $\phi=ab$; usa la regla de la cadena.

**Solución.** Con $\ell=-\frac1{2\sigma^2}\sum(y_i-\phi x_i)^2$, $\partial\ell/\partial\phi=\frac1{\sigma^2}\sum(y_i-\phi x_i)x_i$ y $\partial^2\ell/\partial\phi^2=-S/\sigma^2$, $S=\sum x_i^2$. En un punto con $\partial\ell/\partial\phi=0$, la hessiana en $(a,b)$ es $\frac{\partial^2\ell}{\partial\phi^2}\nabla\phi\nabla\phi^\top=-\frac{S}{\sigma^2}\begin{pmatrix}b^2&ab\\ab&a^2\end{pmatrix}$, de determinante 0: es plana en la dirección $(a,-b)$, tangente a la hipérbola.

**Ejercicio 10.5** ★★☆. Demuestra que en una logística sin covariables ($\operatorname{logit}p=\alpha$) con todos los $y_i=1$ hay separación, y que con previa $\alpha\sim N(0;\,s^2)$ la moda posterior satisface $n(1-p)=\alpha/s^2$.

**Pista.** Con $\beta^*=1$ (el coeficiente de la columna de unos), $x_i^\top\beta^*=1>0$ para todos.

**Solución.** Todas las observaciones son 1 y $x_i^\top\beta^*=1>0$: separación. La log-posterior es $n\log p-\alpha^2/(2s^2)$ con $p=\operatorname{logit}^{-1}\alpha$; su derivada es $n(1-p)-\alpha/s^2$, que se anula donde dice el enunciado: hay moda finita porque el término de la previa crece sin cota.

**Ejercicio 10.6** ★★☆. En el banco, las celdas con $p_i$ cerca de 0,5 son las de 50 a 58 °C. Explica, con [Proposición 10.15](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-centrar), por qué centrar en 54 °C daría una correlación aún menor que centrar en 50 °C, y por qué centrar en la media de las temperaturas probadas (50 °C) ya ayuda tanto.

**Pista.** Mira dónde están los pesos $w_i=p_i(1-p_i)$ y qué pasaba con $c=0$.

**Solución.** La correlación se anula cuando $c$ es la media de las $x_i$ ponderada por $w_i$, y los pesos grandes están entre 50 y 58 °C, así que esa media queda cerca de 54. Con $c=0$ (sin centrar), $\sum w_i(x_i-c)$ es enorme frente a la raíz de los términos diagonales y la correlación es casi $-1$; con $c=50$ queda un desajuste de unos 4 °C, chico frente a la dispersión de las temperaturas con peso, y la correlación baja a $-0{,}52$.

**Ejercicio 10.7** ★★★. Demuestra que en una logística con separación perfecta y previa $\beta\sim N(0,s^2I)$ la moda posterior existe y es única, aunque el estimador de máxima verosimilitud no exista.

**Pista.** La log-posterior es continua, estrictamente cóncava por [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava), y $\log L\le0$. Mira qué hace cuando $\|\beta\|\to\infty$.

**Solución.** Sea $h(\beta)=\log L(\beta)-\|\beta\|^2/(2s^2)$. Como $\log L\le0$, $h(\beta)\le-\|\beta\|^2/(2s^2)$, que tiende a $-\infty$. Toma $R$ con $-R^2/(2s^2)<h(0)$: fuera de la bola cerrada $B_R$, $h<h(0)$, así que el supremo de $h$ es el de $h$ en $B_R$, un compacto donde la función continua $h$ alcanza su máximo. Existe la moda, y por la concavidad estricta de [Teorema 10.4](https://aaramirez.github.io/mate-estadistica-bayesiana/10-regresion-no-lineal-y-glm.html#bay10-concava) es única. La previa hace lo que la verosimilitud sola no puede: pone un techo que baja en todas las direcciones.

**Ejercicio 10.8** ★★★. Con la previa sobre $(a,b)$ de la logística sin centrar, ¿qué previa induce sobre $(\alpha,\beta)$ centrada? Si se ponen $a\sim N(0;\,2{,}5^2)$ y $b\sim N(0;\,2{,}5^2)$ independientes, ¿son independientes $\alpha=a+50b$ y $\beta=10b$? Calcula su correlación previa y di qué previa está asumiendo, sin querer, sobre el logit a 50 °C.

**Pista.** Una transformación lineal de normales es normal; calcula la matriz de covarianzas $A\Sigma A^\top$.

**Solución.** $\operatorname{Var}\alpha=2{,}5^2(1+2500)=15\,631$, $\operatorname{Var}\beta=625$, $\operatorname{Cov}=2{,}5^2\cdot500=3125$; la correlación es $3125/\sqrt{15\,631\cdot625}=0{,}9998$. La previa «débil» sobre $b$ por grado dice que el logit a 50 °C tiene desviación 125: probabilidades de falla prácticamente 0 o 1. La escala de la previa debe pensarse en la de la covariable: por eso se centra y escala antes de poner la previa.

## Con la IA

### Prompt para la IA: Escribe mi modelo no lineal en PyMC

```
Te voy a describir una curva que quiero ajustar (la fórmula, qué significa cada parámetro y en qué unidades están los datos). Ayúdame a elegir previas débilmente informativas en la escala de cada parámetro, a decidir qué parámetros conviene muestrear en logaritmo y a escribir el modelo en PyMC. Después, dime qué gráficos y qué diagnósticos de ArviZ revisar y qué haría si aparece una cresta en el gráfico de pares.
```

### Prompt para la IA: Revisa mi demostración de la concavidad

```
Te voy a pasar mi demostración de que la log-posterior de una regresión de Poisson con previa normal es estrictamente cóncava. Revisa el cálculo de la hessiana y el argumento de unicidad del máximo. Señala el primer error sin darme la demostración completa.
```

## La idea clave

Un modelo no lineal o un GLM tiene una verosimilitud que se escribe sin problema pero no se combina con ninguna previa en una familia conocida: la posterior se evalúa punto por punto, sin su constante, y se recorre con una malla o con MCMC. Con enlace canónico y previa normal tiene una sola cima; la temperatura del 50 % del banco, 53,9 °C entre 51,0 y 56,9, sale de una malla de dos parámetros, y la curva de degradación, de un Metropolis de cuatro. Lo que el muestreador sufre son las crestas: parámetros que los datos no separan, datos que separan las clases y parametrizaciones que tuercen la posterior. La previa contiene lo que los datos no ven, y centrar o reparametrizar endereza lo que el muestreador tiene que caminar. **Si se puede escribir la verosimilitud, se puede hacer inferencia bayesiana: el cálculo lo pone el muestreador.**

## Pruébate

### Pruébate

- **¿Por qué la curva $a\,e^{bx}$ no tiene fórmula cerrada para su máximo si es lineal en $a$?**
  Respuesta: Porque el mejor $a$ para cada $b$ sí tiene fórmula, pero la ecuación de $b$ no se despeja: basta un parámetro no lineal.
- **¿Qué garantiza que la posterior de una logística con previa normal tenga una sola moda?**
  Respuesta: Que la log-posterior es estrictamente cóncava: la hessiana es $-\sum p_i(1-p_i)x_ix_i^\top-\Sigma_0^{-1}$, definida negativa.
- **¿Dónde es más ancha la banda creíble de la probabilidad de falla del banco y por qué?**
  Respuesta: Cerca de 54 °C, donde la curva sube: ahí pequeños cambios de pendiente o de punto medio mueven mucho la probabilidad.
- **¿Qué aprende la posterior sobre un parámetro que la verosimilitud no ve?**
  Respuesta: Nada: su posterior condicional es su previa condicional.
- **¿Qué pasa con la máxima verosimilitud de una logística con separación perfecta?**
  Respuesta: No existe: la verosimilitud se acerca a 1 sin alcanzarlo al crecer el coeficiente.
- **¿Por qué centrar la temperatura mejora la mezcla de un Metropolis?**
  Respuesta: Porque quita la correlación entre ordenada al origen y pendiente: la cresta se vuelve una elipse y un mismo paso sirve en todas las direcciones.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la previa de Cauchy con escala 2,5 que propusieron Gelman y coautores para la logística y por qué cola pesada?
   Pista: busca «weakly informative default prior logistic regression Cauchy 2.5».
2. ¿Qué es el método de Firth y cómo se relaciona con la previa de Jeffreys en la logística con separación?
   Pista: busca «Firth bias reduction logistic regression Jeffreys prior».
3. ¿Qué es la sobredispersión en un conteo y cómo la tratan la binomial negativa y el efecto aleatorio por observación?
   Pista: busca «overdispersion Poisson regression negative binomial observation-level random effect».
4. ¿Cómo es el modelo de Arrhenius que usan las pruebas aceleradas de vida para extrapolar de la temperatura del ensayo a la de uso?
   Pista: busca «Arrhenius model accelerated life testing activation energy».
5. ¿Qué es un modelo no lineal de efectos mixtos y cómo lo usan la farmacocinética y Stan con Torsten?
   Pista: busca «nonlinear mixed effects pharmacokinetics Stan Torsten».

## Para saber más

### Para saber más

- [Bambi](https://bambinos.github.io/bambi/) · modelos bayesianos con fórmulas sobre PyMC, con ejemplos de logística y Poisson, en inglés
- [brms](https://paulbuerkner.com/brms/) · el paquete de R que escribe modelos de regresión en Stan, en inglés
- [A weakly informative default prior distribution for logistic and other regression models](https://arxiv.org/abs/0901.4011) · Gelman, Jakulin, Pittau y Su (2008), en inglés
- [Prior choice recommendations](https://github.com/stan-dev/stan/wiki/Prior-Choice-Recommendations) · recomendaciones de previas del equipo de Stan, en inglés
- [Generalized linear model](https://en.wikipedia.org/wiki/Generalized_linear_model) · el modelo lineal generalizado, en inglés
- [Separation (statistics)](https://en.wikipedia.org/wiki/Separation_%28statistics%29) · la separación perfecta y sus remedios, en inglés
- [Identifiability](https://en.wikipedia.org/wiki/Identifiability) · la identificabilidad de un modelo estadístico, en inglés

---

# Modelos jerárquicos y Bayes empírico

*La planta 3 de la fábrica probó 3 celdas y ninguna salió defectuosa. ¿Su tasa de falla es 0? Sola, su intervalo creíble va de 0,6 % a 60 %. Junto con las otras diecinueve plantas, que en total tienen 120 defectuosas en 2613 celdas, su estimación es 4,6 %, entre 2,3 % y 7,6 %. Un modelo jerárquico pone a las veinte plantas bajo una distribución común cuya dispersión se estima con los datos: las plantas chicas se acercan a la media de todas y las grandes casi no se mueven. Este capítulo arma ese modelo, demuestra la contracción como promedio ponderado por precisiones, resuelve las ocho escuelas de Rubin, explica por qué el muestreador diverge en el embudo de Neal y cómo lo arregla la parametrización no centrada, y compara con el Bayes empírico, que estima la previa con los mismos datos.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html) estimó la tasa de cada planta con una previa beta común ajustada con los datos y encontró, en la paradoja de Stein, que estimar muchas medias a la vez conviene más que estimar cada una sola. Aquí esa previa común deja de fijarse y pasa a ser parte del modelo, con sus propios parámetros y su propia previa. La versión clásica, con efectos aleatorios, **REML** (*restricted maximum likelihood*, máxima verosimilitud restringida) y **BLUP** (*best linear unbiased predictor*, el mejor predictor lineal insesgado), está en [Modelos lineales, cap. 12](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html).

## Tres opciones: un modelo por grupo, un solo modelo o un modelo jerárquico

> **Imagínalo así.** Un restaurante nuevo tiene tres reseñas, todas de cinco estrellas; otro tiene trescientas con un promedio de 4,1. ¿Cuál es mejor? Nadie cree que el nuevo sea perfecto: con tres reseñas, uno supone que es más o menos como los restaurantes de la zona, un poco mejor quizás. Con trescientas, el promedio del restaurante habla por sí solo. Esa intuición, prestarle al que tiene pocos datos la información de los demás en proporción a lo poco que sabe de sí mismo, es un modelo jerárquico.

**Observación 11.1** (La fábrica). Celdas Ejemplo tiene veinte plantas (datos ficticios de `celdas.py`, semilla 2026). Cada una probó un número distinto de celdas, de 3 a 500, y encontró $y_j$ defectuosas: en total 120 de 2613, una proporción agrupada de 0,0459. La planta 3 probó 3 celdas y no halló ninguna defectuosa; la planta 13, la problemática, halló 24 en 300 (0,080); la 15, 2 en 20 (0,10). Como los datos son simulados, se conocen las tasas verdaderas de cada planta, que solo se usan para medir errores.

Hay tres maneras de estimar la tasa $p_j$ de cada planta.

**Sin agrupar** (*no pooling*): un modelo por planta, $y_j\sim\text{Binomial}(n_j,p_j)$ con previas independientes. Con previa uniforme, la planta 3 tiene posterior $\text{Beta}(1,4)$, con intervalo del 95 % (0,0063; 0,6024): honesto, e inútil. Y la planta 15, con 2 de 20, queda en 0,10, el doble que la fábrica, con un intervalo que va de 0,03 a 0,30.

**Todo agrupado** (*complete pooling*): un solo $p$ para todas, 0,0459. Ignora que la planta 13 parece distinta.

**Jerárquico** (*partial pooling*, agrupamiento parcial): cada planta tiene su $p_j$, pero los veinte vienen de una distribución común cuya dispersión se estima. Si las plantas resultan parecidas, el modelo se acerca al agrupado; si resultan distintas, al sin agrupar. Lo decide la evidencia.

*Diagrama: **Las veinte plantas, cada una sola.** Ordenadas por celdas probadas, de 3 a 500, cada planta con su proporción de defectuosas y su intervalo creíble del 95 % con previa uniforme. La línea vertical es la proporción agrupada, 0,0459. Los intervalos de las plantas chicas son enormes (el de la planta 3 llega a 0,60); solo el de la planta 13 queda casi entero a la derecha de la línea.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-1))

¿Cuándo tiene sentido el jerárquico? Cuando las plantas son **intercambiables** (*exchangeable*) en el sentido del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html): antes de ver los datos no hay razón para esperar que una tenga más fallas que otra en una dirección conocida. El teorema de De Finetti dice entonces que las $p_j$ se comportan como extraídas, independientes, de una distribución común desconocida. El modelo jerárquico es esa representación con la distribución común parametrizada. Si se sabe algo que distingue a las plantas (la antigüedad de la línea, el proveedor del cátodo), eso entra como covariable y la intercambiabilidad se pide condicionada a ella.

*Diagrama: **¿Agrupar, no agrupar o jerárquico?** Si los grupos no son intercambiables, modelos separados o covariables. Si lo son y tienen pocos datos o muy desiguales, el jerárquico; si todos tienen muchísimos, las tres opciones coinciden. Los dos extremos son casos del jerárquico: $\tau\to0$ es agruparlo todo y $\tau\to\infty$, no agrupar nada.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-2))

> **Laboratorio interactivo: Tres opciones lado a lado: sin agrupar, todo agrupado y jerárquico, con el error de cada una frente a tasas verdaderas simuladas con semilla**
>
> Las veinte plantas, ordenadas por celdas probadas, con su tasa verdadera (la raya), la estimación sin agrupar, la agrupada y la jerárquica. La lectura da el error cuadrático medio de cada una contra la verdad. Con los datos de la fábrica son 0,0181, 0,0193 y 0,0164. «Otra semilla» saca nuevos conteos con las mismas tasas verdaderas; «Repetir con 50 semillas» acumula el promedio. Mira en qué plantas falla cada opción: la cruda en las chicas, la agrupada en la 13.
>
> Las tasas verdaderas son las de la simulación de celdas.py. «Otra semilla» saca nuevos conteos y_j ~ Binomial(n_j, p_j) con esas tasas y vuelve a estimar. Sin agrupar: y_j/n_j. Agrupado: Σy/Σn. Jerárquico: media posterior del logit-normal con μ ~ N(−3,5; 1²) y τ ~ seminormal(1), en malla.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-3

## Hiperparámetros e hiperprevias

**Definición 11.2** (modelo jerárquico). Un **modelo jerárquico** (*hierarchical model*) de dos niveles tiene datos $y_j$ de $J$ grupos, parámetros de grupo $\theta_j$ e **hiperparámetros** (*hyperparameters*) $\phi$, con

$$
y_j\mid\theta_j\sim p(y_j\mid\theta_j),\qquad \theta_j\mid\phi\overset{\text{iid}}\sim p(\theta\mid\phi),\qquad \phi\sim\pi(\phi),\tag{11.1}
$$

todos condicionalmente independientes. La distribución $\pi(\phi)$ es la **hiperprevia** (*hyperprior*). La posterior conjunta es $\pi(\theta,\phi\mid y)\propto\pi(\phi)\prod_jp(\theta_j\mid\phi)\,p(y_j\mid\theta_j)$.

Para las plantas, el nivel de grupo es el logit de la tasa: $\theta_j=\operatorname{logit}p_j\sim N(\mu,\tau^2)$. El hiperparámetro $\mu$ es el logit de la tasa típica y $\tau$, la desviación entre plantas en la escala logit. Las hiperprevias: $\mu\sim N(-3{,}5;\ 1^2)$, centrada en $\operatorname{logit}0{,}03\approx-3{,}48$ porque «la experiencia dice 3 %», y $\tau\sim$ seminormal de escala 1. Con $\tau=1$, la mitad de las plantas tendría momios entre 0,5 y 2 veces los típicos: es un techo generoso.

*Diagrama: **Grafo de placas** (*plate diagram*) **del modelo de las plantas.** Los hiperparámetros $\mu$ y $\tau$ apuntan al logit $\theta_j$ de cada planta, que junto con las celdas probadas $n_j$ apunta a las defectuosas $y_j$. La placa repite el bloque para $j=1,\dots,20$. Los círculos son desconocidos; el lleno, observado; el cuadro, fijo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-3))

**Proposición 11.3** (la posterior de los hiperparámetros y la de cada grupo). En el modelo [(11.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-jer), (a) la posterior marginal de $\phi$ es

$$
\pi(\phi\mid y)\propto\pi(\phi)\prod_{j=1}^Jp(y_j\mid\phi),\qquad p(y_j\mid\phi)=\int p(y_j\mid\theta)\,p(\theta\mid\phi)\,d\theta;\tag{11.2}
$$

(b) dado $\phi$, los $\theta_j$ son independientes a posteriori, y cada uno depende solo de su $y_j$: $\pi(\theta_j\mid\phi,y)\propto p(\theta_j\mid\phi)\,p(y_j\mid\theta_j)$.

**Demostración · [Proposición 11.3](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marginal).** (a) Integra la posterior conjunta en $\theta=(\theta_1,\dots,\theta_J)$: como el integrando es un producto de factores que dependen cada uno de un solo $\theta_j$, la integral múltiple es el producto de las integrales, $\int\prod_jp(\theta_j\mid\phi)p(y_j\mid\theta_j)\,d\theta=\prod_jp(y_j\mid\phi)$. (b) Divide la conjunta entre la marginal de (a): $\pi(\theta\mid\phi,y)=\prod_j\big[p(\theta_j\mid\phi)p(y_j\mid\theta_j)/p(y_j\mid\phi)\big]$, un producto de densidades en cada $\theta_j$. $\blacksquare$

∎

La proposición da el algoritmo de la malla que usan los laboratorios: se calcula $\pi(\mu,\tau\mid y)$ con [(11.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-marg) en una malla de $(\mu,\tau)$, haciendo veinte integrales de una dimensión por punto, y luego se promedia la posterior de cada planta sobre esa malla. Con dos hiperparámetros alcanza; con más, **MCMC** (*Markov chain Monte Carlo*) del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

¿Y si no se quiere opinar sobre $\tau$? La previa «no informativa» de escala, $\pi(\tau)\propto1/\tau$, aquí es un error.

**Proposición 11.4** (la previa 1/τ da una posterior impropia). En el modelo de las plantas con $\mu$ con previa propia y $\pi(\tau)\propto1/\tau$ en $(0,\infty)$, la posterior de $\tau$ no es integrable.

**Demostración · [Proposición 11.4](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-impropia).** Sea $g(\tau)=\int\pi(\mu)\prod_jp(y_j\mid\mu,\tau)\,d\mu$, de modo que $\pi(\tau\mid y)\propto g(\tau)/\tau$. Cuando $\tau\to0$, la normal $N(\mu,\tau^2)$ se concentra en $\mu$ y, como la binomial es continua y acotada en $\theta$, $p(y_j\mid\mu,\tau)\to p(y_j\mid\theta=\mu)$. Como cada $p(y_j\mid\mu,\tau)$ es una probabilidad, el integrando de $g$ está acotado por $\pi(\mu)$, que es integrable, y por convergencia dominada $g(\tau)\to g(0)=\int\pi(\mu)\prod_jp(y_j\mid\mu)\,d\mu>0$. Entonces existe $\varepsilon>0$ con $g(\tau)\ge g(0)/2$ en $(0,\varepsilon)$, y $\int_0^\varepsilon g(\tau)/\tau\,d\tau\ge\frac{g(0)}2\int_0^\varepsilon\frac{d\tau}\tau=\infty$. $\blacksquare$

∎

La causa: los datos nunca descartan que las plantas sean idénticas ($\tau=0$ es siempre plausible), y $1/\tau$ pone masa infinita cerca de 0. Las alternativas son una previa uniforme en $\tau$ (propia a posteriori con $J\ge3$), una seminormal o una semi-Cauchy, como recomienda Gelman (2006).

**Ejemplo 11.5** (el jerárquico de las plantas en PyMC). En PyMC, el modelo se escribe en su forma no centrada (la sección «Parametrización centrada y no centrada» explica por qué):

```
with pm.Model() as jerarquico:
    mu = pm.Normal("mu", -3.5, 1)                 # logit de la tasa típica: la experiencia dice 3 %
    tau = pm.HalfNormal("tau", 1)                 # cuánto difieren las plantas, en logit
    z = pm.Normal("z", 0, 1, shape=20)
    p = pm.Deterministic("p", pm.math.invlogit(mu + tau * z))
    pm.Binomial("y", n=d["celdas"].values, p=p, observed=d["defectuosas"].values)
    idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, target_accept=0.95)
```

En 12 segundos y sin divergencias da $\mu$ con media $-3{,}07$, 95 % $(-3{,}3;\,-2{,}8)$, es decir, una tasa típica de 4,4 %, y $\tau$ con media 0,235, 95 % (0,015; 0,56). La malla de los laboratorios da lo mismo: $-3{,}074$ y 0,236. Las plantas: la 3 queda en 0,0457 (0,024; 0,076), la 13 en 0,0595 (0,041; 0,089) y la 15 en 0,049 (0,028; 0,084); la malla da 0,0455, 0,0593 y 0,0490.

*Diagrama: **La posterior de $\tau$.** La previa seminormal, casi plana en este rango, y la posterior de $\tau$ en la malla, con media 0,24 y el 95 % entre 0,015 y 0,56. La raya marca el $\hat\tau=0{,}18$ de Bayes empírico. Debajo, qué significa cada $\tau$ en tasas: con $\tau=0{,}23$, el 95 % de las plantas tendría su tasa entre 2,9 % y 6,8 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-4))

## Contracción parcial: los grupos pequeños se acercan a la media común

El caso normal hace visible el mecanismo, y es el de las ocho escuelas.

**Teorema 11.6** (contracción en el modelo normal jerárquico). Si $y_j\mid\theta_j\sim N(\theta_j,\sigma_j^2)$ con $\sigma_j$ conocida y $\theta_j\mid\mu,\tau\sim N(\mu,\tau^2)$, entonces

$$
\theta_j\mid y_j,\mu,\tau\sim N\big(B_j\mu+(1-B_j)\,y_j,\ (1-B_j)\,\sigma_j^2\big),\qquad B_j=\frac{\sigma_j^2}{\sigma_j^2+\tau^2}=\frac{1/\tau^2}{1/\sigma_j^2+1/\tau^2}.\tag{11.3}
$$

La media posterior es el promedio de $y_j$ y $\mu$ ponderado por sus precisiones, y $B_j$ es el **factor de contracción** (*shrinkage factor*).

La idea: es la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) con $\mu$ y $\tau^2$ en el papel de la previa.

**Demostración · [Teorema 11.6](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-contraccion).** Por la proposición [Proposición 11.3](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marginal), $\pi(\theta_j\mid y_j,\mu,\tau)\propto\exp\{-(y_j-\theta_j)^2/(2\sigma_j^2)-(\theta_j-\mu)^2/(2\tau^2)\}$. Con $a=1/\sigma_j^2+1/\tau^2$ y $b=y_j/\sigma_j^2+\mu/\tau^2$, el exponente es $-\frac a2\theta_j^2+b\theta_j+\text{cte}=-\frac a2(\theta_j-b/a)^2+\text{cte}$, al completar el cuadrado. Es una normal de media $b/a$ y varianza $1/a$. Como $\frac{1/\tau^2}{a}=B_j$ y $\frac{1/\sigma_j^2}{a}=1-B_j$, la media es $B_j\mu+(1-B_j)y_j$; y $1/a=\frac{\sigma_j^2\tau^2}{\sigma_j^2+\tau^2}=(1-B_j)\sigma_j^2$. $\blacksquare$

∎

**Corolario 11.7** (la marginal de cada grupo). En el mismo modelo, $y_j\mid\mu,\tau\sim N(\mu,\ \sigma_j^2+\tau^2)$, independientes entre grupos.

**Demostración · [Corolario 11.7](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marg-normal).** $y_j=\theta_j+e_j$ con $\theta_j\sim N(\mu,\tau^2)$ y $e_j\sim N(0,\sigma_j^2)$ independientes, y la suma de normales independientes es normal con las medias y las varianzas sumadas. La independencia entre grupos viene de [Proposición 11.3](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marginal). $\blacksquare$

∎

Las dos piezas explican la contracción: si $\sigma_j$ es grande (un grupo con pocos datos), $B_j$ se acerca a 1 y la estimación va casi entera a $\mu$; si $\tau$ es grande frente a $\sigma_j$, $B_j$ es chico y el grupo se queda con su $y_j$. Con $\tau=0$ todo se agrupa; con $\tau\to\infty$, nada.

La binomial con previa beta hace lo mismo con otras cuentas. Con $p_j\sim\text{Beta}(a,b)$ y media común $\bar m=a/(a+b)$,

$$
E(p_j\mid y_j,a,b)=\frac{a+y_j}{a+b+n_j}=B_j\,\bar m+(1-B_j)\frac{y_j}{n_j},\qquad B_j=\frac{a+b}{a+b+n_j},\tag{11.4}
$$

como se verifica multiplicando por $a+b+n_j$. El tamaño $a+b$ hace el papel de $\sigma_j^2/\tau^2$: es el número de celdas que vale la previa. Con la previa de Bayes empírico de la última sección, $a+b=727$: la planta 3 tiene $B=727/730=0{,}996$, la 13 tiene $B=727/1027=0{,}708$ y la 17, con 500 celdas, $B=0{,}593$.

*Diagrama: **La media posterior como promedio ponderado.** Para las plantas 3, 13 y 17, una barra de la proporción cruda a la media común 0,0458 y un punto en la estimación [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb). La planta 3, con $B=0{,}996$, queda pegada a la media; la 13 recorre el 71 % del camino y la 17, el 59 %.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-6))

*Diagrama: **Contracción parcial de las veinte plantas.** Arriba, la proporción cruda de cada planta; abajo, su media posterior jerárquica; una línea une las dos y el punto crece con las celdas probadas. Las chicas, como la 3 y la 15, viajan casi hasta la media común; las grandes apenas se mueven; la 13 baja de 0,080 a 0,059 pero sigue siendo la más alta.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-5))

> **Laboratorio interactivo: Tasas de falla en veinte fábricas: mueve la varianza entre fábricas y mira cada estimación deslizarse hacia la media común**
>
> Las veinte plantas de la fábrica: arriba su proporción cruda, abajo su estimación jerárquica con el $\tau$ que elijas, y $\mu$ fijado en el valor que hace más probable a los datos para ese $\tau$. Con $\tau=0$ todas caen en la agrupada; con $\tau=1{,}5$ casi cada una se queda en su cruda. La lectura dice cuánto camino recorre cada planta hacia la media común. La gráfica de abajo es la log-verosimilitud marginal en función de $\tau$: su máximo, $\hat\tau=0{,}18$, es el Bayes empírico.
>
> Para cada τ, μ se fija en el valor que hace más probable a los datos, μ̂(τ), y cada planta se estima con su media posterior E(p_j | y_j, μ̂, τ), calculada por cuadratura. Con τ = 0 todas las plantas son la misma; con τ grande cada una queda sola.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-1

La contracción no es un truco para que los números se vean razonables: reduce el error. Con los datos de la fábrica, el error cuadrático medio contra las tasas verdaderas es 0,0181 sin agrupar, 0,0193 agrupado y 0,0164 jerárquico. Es la paradoja de Stein del [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html) vista desde el otro lado: James-Stein es un Bayes empírico normal.

> **Laboratorio interactivo: Juego de predicción: una fábrica con solo tres piezas probadas; apuesta cuánto se moverá su estimación hacia la media común y compruébalo**
>
> Elige una planta (por omisión, la 3: 0 defectuosas de 3) y mira lo que dice sola: su proporción cruda y su posterior con previa uniforme. La línea es la proporción de todas las plantas. Apuesta con el deslizador dónde quedará su media posterior en el modelo jerárquico y pulsa «Revelar»: aparece la posterior jerárquica, su media y qué porcentaje del camino recorrió, contra el que apostaste. Prueba después con la 13 y la 17.
>
> Antes de revelar ves lo que la planta dice sola (su proporción cruda y su posterior con previa uniforme) y la proporción de todas las plantas juntas. Apuesta con el deslizador dónde quedará su media posterior en el modelo jerárquico y luego revela.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-5

## El ejemplo clásico de las ocho escuelas

Rubin (1981) analizó un experimento del Educational Testing Service: ocho escuelas secundarias probaron un programa de preparación para el examen de admisión universitaria SAT (*Scholastic Aptitude Test*), y en cada una se estimó el efecto en puntos con su error estándar.

| Escuela | A | B | C | D | E | F | G | H |
|---|---|---|---|---|---|---|---|---|
| Efecto estimado $y_j$ | 28 | 8 | −3 | 7 | −1 | 1 | 18 | 12 |
| Error estándar $\sigma_j$ | 15 | 10 | 16 | 11 | 9 | 11 | 10 | 18 |

Sin agrupar, la escuela A parece haber ganado 28 puntos. Agrupando todo, el efecto común ponderado por precisiones es 7,69 con error estándar 4,07. La prueba clásica de homogeneidad da $Q=\sum(y_j-7{,}69)^2/\sigma_j^2=4{,}71$ con 7 grados de libertad y $p=0{,}70$: nada contra la igualdad. ¿Quiere decir que el programa rindió lo mismo en las ocho? Tampoco: con errores tan grandes, los datos no pueden distinguir. El jerárquico normal $y_j\sim N(\theta_j,\sigma_j^2)$, $\theta_j\sim N(\mu,\tau^2)$ deja esa pregunta abierta y la contesta con una distribución para $\tau$.

**Proposición 11.8** (la posterior marginal de τ en el modelo normal). Con previa plana para $\mu$ y previa $\pi(\tau)$,

$$
\pi(\tau\mid y)\propto\pi(\tau)\,V_\mu^{1/2}\prod_{j=1}^J(\sigma_j^2+\tau^2)^{-1/2}\exp\Big(-\frac{(y_j-\hat\mu)^2}{2(\sigma_j^2+\tau^2)}\Big),\tag{11.5}
$$

donde $\hat\mu=\sum_jy_jw_j/\sum_jw_j$, $w_j=1/(\sigma_j^2+\tau^2)$ y $V_\mu=1/\sum_jw_j$. Además, $\mu\mid\tau,y\sim N(\hat\mu,V_\mu)$.

**Demostración · [Proposición 11.8](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-ptau).** Por el corolario [Corolario 11.7](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marg-normal), $p(y\mid\mu,\tau)=\prod_j(2\pi)^{-1/2}w_j^{1/2}\exp\{-w_j(y_j-\mu)^2/2\}$. Desarrolla $\sum_jw_j(y_j-\mu)^2=\sum_jw_j(y_j-\hat\mu)^2+(\mu-\hat\mu)^2\sum_jw_j$: el término cruzado es $2(\hat\mu-\mu)\sum_jw_j(y_j-\hat\mu)=0$ por la definición de $\hat\mu$. Como función de $\mu$, lo que queda es una normal de media $\hat\mu$ y varianza $V_\mu$, que es $\mu\mid\tau,y$. Su integral en $\mu$ vale $\sqrt{2\pi V_\mu}$. Así $p(y\mid\tau)=\int p(y\mid\mu,\tau)\,d\mu\propto V_\mu^{1/2}\prod_jw_j^{1/2}\exp\{-w_j(y_j-\hat\mu)^2/2\}$, y basta multiplicar por $\pi(\tau)$. $\blacksquare$

∎

Con previa uniforme en $\tau$, [(11.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-ptau) tiene su moda en $\tau=0$, pero no es un pico: decae despacio, con media 6,52, mediana 5,23 y el 95 % entre 0,24 y 20,5. La posterior de cada escuela se obtiene promediando [(11.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-contr) sobre esa distribución de $\tau$ (y la de $\mu$ dado $\tau$): la escuela A queda en 11,4 (desviación 8,3), la C en 6,1 y las demás entre 5 y 11. El análisis no dice que el programa fue igual en todas; dice que con estos datos no se puede afirmar que la A haya sido mucho mejor, y lo cuantifica.

*Diagrama: **Las ocho escuelas en función de $\tau$.** Arriba, $E(\theta_j\mid\tau,y)$ para $\tau$ de 0 a 30: las ocho líneas salen juntas de 7,7 y se abren hacia los efectos observados. Abajo, la posterior de $\tau$ con previa uniforme: la moda en 0 y casi toda la masa por debajo de 15, así que el resultado promedia la parte izquierda del abanico.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-7))

*Diagrama: **Tres análisis de las ocho escuelas.** Para cada escuela, el efecto observado con ±2 errores estándar (sin agrupar) y la media posterior jerárquica con ±2 desviaciones; la línea vertical es la agrupada, 7,7. La escuela A pasa de 28 a 11,4 y la C, de −3 a 6,1.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-8))

## Parametrización centrada y no centrada

El modelo de las ocho escuelas se puede escribir de dos maneras equivalentes.

**Definición 11.9** (parametrización centrada y no centrada). En la **parametrización centrada** (*centered parameterization*) se muestrean $\theta_j$, $\mu$ y $\tau$ con $\theta_j\sim N(\mu,\tau^2)$. En la **no centrada** (*non-centered parameterization*) se muestrean $z_j$, $\mu$ y $\tau$ con $z_j\sim N(0,1)$ y se define $\theta_j=\mu+\tau z_j$.

Las dos describen el mismo modelo, porque si $z\sim N(0,1)$ entonces $\mu+\tau z\sim N(\mu,\tau^2)$. Lo que cambia es la geometría. En la centrada, la desviación de $\theta_j$ alrededor de $\mu$ es $\tau$: cuando $\tau$ es grande, los $\theta_j$ se mueven mucho; cuando es chico, quedan apretados contra $\mu$. En el plano $(\theta_j,\log\tau)$, la región probable es un **embudo**: ancha arriba y con un cuello finísimo abajo. La curvatura de la log-densidad en la dirección de $\theta_j$ es $1/\tau^2$, que cambia en órdenes de magnitud a lo largo del embudo.

Neal (2003) lo aisló en un ejemplo sin datos, el **embudo de Neal** (*Neal's funnel*): $v\sim N(0,3^2)$ y nueve $x_k\mid v\sim N(0,e^v)$. Con $v=-6$, la desviación de las $x$ es $e^{-3}=0{,}05$; con $v=6$, $e^3=20$. El Monte Carlo hamiltoniano del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html) usa un paso $\varepsilon$ fijo en cada trayectoria: el paso que sirve en la boca es enorme en el cuello, y ahí el integrador de salto de rana (*leapfrog*) se sale de la trayectoria y la energía se dispara. Eso es una **divergencia** (*divergent transition*): Stan, PyMC y NumPyro la reportan, y es una señal de que hay una región de la posterior que la cadena no está visitando. Achicar el paso ayuda poco y cuesta mucho. La no centrada convierte el embudo en una normal redonda en $(v,z)$, que el mismo paso recorre sin problemas; las $x$ se recuperan como $e^{v/2}z$. Betancourt y Girolami (2015) estudiaron esa geometría en modelos jerárquicos.

*Diagrama: **El embudo de Neal en sus dos parametrizaciones.** A la izquierda, $(x,v)$ centrada: muestras exactas sobre la región del 95 % de $x$ dado $v$, ancha arriba y con un cuello donde $|x|<0{,}1$. A la derecha, $(z,v)$ no centrada: una región redonda. Es el mismo modelo en otros ejes.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-9))

> **Laboratorio interactivo: El embudo de Neal: compara cómo muestrean la parametrización centrada y la no centrada**
>
> El laboratorio corre 2000 iteraciones de Monte Carlo hamiltoniano con paso $\varepsilon$ fijo y $L$ pasos de salto de rana sobre el embudo de Neal de diez dimensiones (semilla 2026). A la izquierda, las muestras en $(x_1,v)$ con las divergencias marcadas; a la derecha, el histograma de $v$ contra su densidad exacta $N(0,9)$. En la centrada aparecen divergencias en el cuello y la cola izquierda de $v$ queda corta: la lectura compara $P(v<-3)$ simulada con la exacta, 0,159. Cambia a la no centrada con el mismo $\varepsilon$.
>
> El embudo de Neal (2003): v ~ N(0, 3²) y, dado v, nueve x_k ~ N(0, e^v). Es el mismo modelo que un jerárquico con log τ = v sin datos. Monte Carlo hamiltoniano con paso ε fijo, L pasos de salto de rana (leapfrog) y 2000 iteraciones. Una divergencia es una trayectoria cuya energía se dispara (error mayor que 1000) o deja de ser finita.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-2

¿Cuál conviene? No hay una que gane siempre. La no centrada es mejor cuando los datos de cada grupo informan poco frente a la variación entre grupos ($\sigma_j$ grande frente a $\tau$), como en las ocho escuelas o en las plantas chicas; la centrada, cuando cada grupo tiene muchos datos, porque entonces la verosimilitud fija bien cada $\theta_j$ y es la no centrada la que acopla $z_j$ con $\tau$. En modelos grandes se elige grupo por grupo.

### Práctica (en la terminal): Las ocho escuelas en PyMC, centradas y no centradas

Vas a ajustar el mismo modelo jerárquico de las ocho escuelas en sus dos parametrizaciones y a contar las divergencias que reporta **NUTS** (*No-U-Turn Sampler*), el Monte Carlo hamiltoniano de PyMC. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `ocho_escuelas.py` en la carpeta. Usa la previa clásica del ejemplo de PyMC, $\mu\sim N(0,5^2)$ y $\tau\sim$ semi-Cauchy de escala 5.

```
"""Las ocho escuelas (Rubin, 1981) en PyMC: parametrización centrada y no centrada.

Uso: python ocho_escuelas.py   (en la carpeta estadistica-bayesiana)
"""
import time

import arviz as az
import matplotlib.pyplot as plt
import numpy as np
import pymc as pm

y = np.array([28, 8, -3, 7, -1, 1, 18, 12.0])      # efecto estimado en cada escuela
sigma = np.array([15, 10, 16, 11, 9, 11, 10, 18.0])  # su error estándar

with pm.Model() as centrada:
    mu = pm.Normal("mu", 0, 5)
    tau = pm.HalfCauchy("tau", 5)
    theta = pm.Normal("theta", mu, tau, shape=8)          # θ_j ~ N(μ, τ²) directamente
    pm.Normal("y", theta, sigma, observed=y)

with pm.Model() as no_centrada:
    mu = pm.Normal("mu", 0, 5)
    tau = pm.HalfCauchy("tau", 5)
    z = pm.Normal("z", 0, 1, shape=8)                     # z_j ~ N(0, 1)
    theta = pm.Deterministic("theta", mu + tau * z)       # θ_j = μ + τ z_j
    pm.Normal("y", theta, sigma, observed=y)

res = {}
for nombre, modelo in [("centrada", centrada), ("no centrada", no_centrada)]:
    t0 = time.time()
    with modelo:
        idata = pm.sample(draws=1000, tune=1000, chains=4, cores=1, random_seed=2026, target_accept=0.95,
                          progressbar=False)
    div = int(idata.sample_stats["diverging"].sum())
    print(f"\n== {nombre}: {time.time() - t0:.0f} s, {div} divergencias de 4000 muestras")
    print(az.summary(idata, var_names=["mu", "tau", "theta"], ci_prob=0.95))
    res[nombre] = idata

fig, ejes = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for eje, (nombre, idata) in zip(ejes, res.items()):
    th0 = idata.posterior["theta"].values[..., 0].ravel()
    lt = np.log(idata.posterior["tau"].values.ravel())
    dv = idata.sample_stats["diverging"].values.ravel()
    eje.scatter(th0[~dv], lt[~dv], s=4, alpha=0.3, label="muestras")
    eje.scatter(th0[dv], lt[dv], s=12, color="red", label="divergencias")
    eje.set_title(f"{nombre}: {dv.sum()} divergencias")
    eje.set_xlabel("θ₁ (escuela A)")
ejes[0].set_ylabel("log τ")
ejes[0].legend()
plt.tight_layout()
plt.savefig("ocho_escuelas.png", dpi=120)
plt.show()
```

2. Ejecútalo:

```
python ocho_escuelas.py
```

**Qué observar:** aun con `target_accept=0.95`, la centrada reporta **75 divergencias** de 4000 muestras, con $\hat R=1{,}02$ y un tamaño efectivo de solo 142 para $\tau$; PyMC avisa que $\hat R$ pasa de 1,01. La no centrada, con el mismo paso de adaptación, tiene **0 divergencias**, $\hat R=1{,}00$ y un tamaño efectivo de 2244 para $\tau$. En la gráfica, las divergencias de la centrada se juntan abajo, donde $\log\tau$ es chico: el cuello del embudo. Las medias también difieren: la centrada da $\tau$ 3,8 y la no centrada 3,6, porque la centrada no entra al cuello y sesga $\tau$ hacia arriba. Con esta previa, la escuela A queda en 6,1 y $\mu$ en 4,4, más abajo que con la previa uniforme del texto, porque $N(0,5^2)$ tira de $\mu$ hacia 0. En Windows sin compilador de C, PyTensor avisa que usa Python puro: las dos corridas tardaron 17 y 6 segundos.

## Bayes empírico: estimar la previa con los datos

**Definición 11.10** (Bayes empírico). El **Bayes empírico** (*empirical Bayes*) paramétrico estima los hiperparámetros maximizando la verosimilitud marginal [(11.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-marg), $\hat\phi=\arg\max_\phi\prod_jp(y_j\mid\phi)$, y después usa $\pi(\theta_j\mid y_j,\hat\phi)$ como si $\hat\phi$ fuera conocida.

Para las plantas con previa beta, la marginal de cada planta es la beta-binomial,

$$
p(y_j\mid a,b)=\binom{n_j}{y_j}\frac{B(a+y_j,\ b+n_j-y_j)}{B(a,b)},
$$

y su máximo en $(a,b)$ es $\text{Beta}(33{,}32;\ 693{,}88)$: media 0,0458 y $a+b=727$, una previa que vale como 727 celdas. Es la previa del [cap. 4](https://aaramirez.github.io/mate-estadistica-bayesiana/04-estimacion-y-decision.html). Por [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb), las estimaciones son 0,0456 para la planta 3, 0,0558 para la 13 y 0,0473 para la 15. En la versión logit-normal, el máximo de la marginal está en $\hat\mu=-3{,}052$ y $\hat\tau=0{,}184$.

Las medias de Bayes empírico casi coinciden con las del jerárquico completo. La diferencia está en los intervalos: Bayes empírico trata a $\hat\tau$ como si se conociera, cuando con veinte plantas la posterior de $\tau$ va de 0,015 a 0,56. Los intervalos del 95 % de Bayes empírico beta-binomial miden en promedio 0,028; los del jerárquico completo, 0,044. Para la planta 3, 0,030 contra 0,053. Con las ocho escuelas es peor: el máximo de la marginal está en $\hat\tau=0$, y Bayes empírico agrupa todo y da a las ocho el mismo efecto con la incertidumbre de un solo grupo. El jerárquico completo integra sobre $\tau$ y no se queda atrapado en ese borde.

*Diagrama: **Bayes empírico frente al jerárquico completo.** Para cada planta, ordenadas por celdas probadas, el intervalo del 95 % de Bayes empírico beta-binomial, con la previa $\text{Beta}(33{,}32;\ 693{,}88)$ fijada con los datos, y el del jerárquico logit-normal, que integra la incertidumbre de $\mu$ y $\tau$. Los empíricos son más angostos: en promedio 0,028 contra 0,044.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-diagrama-10))

> **Laboratorio interactivo: Bayes empírico frente a jerárquico completo: compara los intervalos de cada fábrica y mira cuánta incertidumbre se pierde al fijar la previa con los datos**
>
> Las veinte plantas con dos intervalos del 95 % cada una: el de Bayes empírico y el del jerárquico completo. Elige la familia del Bayes empírico, beta-binomial con $\text{Beta}(33{,}32;\ 693{,}88)$ o logit-normal con $(\hat\mu,\hat\tau)$, y una planta para ver sus cifras. La lectura da el ancho medio de cada método y cuánto más angosto es el empírico. Fíjate en que las medias casi no cambian: lo que se pierde es la incertidumbre sobre cuánto se parecen las plantas.
>
> Bayes empírico estima la previa común con los mismos datos y la usa como si fuera conocida. El jerárquico completo le pone previa a μ y τ (N(−3,5; 1²) y seminormal(1)) y la integra: su intervalo suma la incertidumbre de no saber cuánto se parecen las plantas.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#11-lab-4

Bayes empírico sigue siendo útil. Con muchos grupos, $\hat\phi$ se estima bien y la pérdida es chica; es rápido y no exige MCMC. Robbins (1956) lo propuso, Efron y Morris (1975) lo hicieron famoso con los promedios de bateo del béisbol, y hoy está detrás del ajuste de tasas en muchas tablas de clasificación, de la estimación de tasas de clics en publicidad y del suavizado de tasas de enfermedad por municipio. Los BLUP de los modelos mixtos de [Modelos lineales](https://aaramirez.github.io/mate-modelos-lineales/12-efectos-aleatorios.html) son la versión normal y lineal de la misma idea.

> **En la práctica.** **Jerárquicos en todas partes.** Las encuestas electorales estiman la intención de voto por estado o por municipio con **regresión multinivel y postestratificación** (*multilevel regression and poststratification*, MRP), que contrae los distritos con pocas encuestas hacia los parecidos. Los ensayos clínicos multicéntricos y los metaanálisis bayesianos combinan centros o estudios con un efecto común y una dispersión entre ellos, como las ocho escuelas. Las plataformas de pruebas A/B contraen los resultados por segmento. En manufactura, los modelos jerárquicos estiman tasas de falla por planta, por línea o por lote con muestras desiguales, y alimentan el control de calidad y la confiabilidad. En software, `bambi` escribe `"falla ~ (1|planta)"` con la sintaxis de `lme4`, `brms` hace lo mismo en R sobre Stan, y PyMC y NumPyro escriben el modelo a mano, casi siempre en su forma no centrada.

## Ejercicios

**Ejercicio 11.1** ★☆☆. Con la previa $\text{Beta}(33{,}32;\ 693{,}88)$, calcula la media posterior de una planta nueva que probara 100 celdas y encontrara 10 defectuosas, y su factor de contracción.

**Pista.** Usa [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb) con $a+b=727{,}2$.

**Solución.** $E(p\mid y)=(33{,}32+10)/(727{,}2+100)=43{,}32/827{,}2=0{,}0524$. $B=727{,}2/827{,}2=0{,}879$: recorre el 88 % del camino de 0,10 a 0,0458.

**Ejercicio 11.2** ★☆☆. En las ocho escuelas, con $\tau=10$ y $\mu=8{,}13$, calcula $B_A$ y la media condicional de la escuela A.

**Pista.** $B_j=\sigma_j^2/(\sigma_j^2+\tau^2)$ con $\sigma_A=15$.

**Solución.** $B_A=225/325=0{,}692$ y $E(\theta_A\mid y,\mu,\tau)=0{,}692\cdot8{,}13+0{,}308\cdot28=5{,}63+8{,}62=14{,}2$.

**Ejercicio 11.3** ★★☆. Demuestra [(11.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-bb): que $\frac{a+y}{a+b+n}=B\frac{a}{a+b}+(1-B)\frac yn$ con $B=\frac{a+b}{a+b+n}$.

**Pista.** Calcula $1-B$ y multiplica cada término.

**Solución.** $1-B=\frac{n}{a+b+n}$. Entonces $B\frac a{a+b}=\frac{a}{a+b+n}$ y $(1-B)\frac yn=\frac{y}{a+b+n}$; su suma es $\frac{a+y}{a+b+n}$.

**Ejercicio 11.4** ★★☆. En el modelo normal jerárquico, demuestra que $\operatorname{Var}(\theta_j\mid y_j,\mu,\tau)$ es menor que $\sigma_j^2$ y que $\tau^2$, y explica qué significa.

**Pista.** Por [(11.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-contr), la varianza es $\sigma_j^2\tau^2/(\sigma_j^2+\tau^2)$.

**Solución.** $\frac{\sigma_j^2\tau^2}{\sigma_j^2+\tau^2}=\sigma_j^2\cdot\frac{\tau^2}{\sigma_j^2+\tau^2}<\sigma_j^2$ y, por simetría, $<\tau^2$. Las precisiones se suman: la posterior sabe más que el dato solo y más que la distribución común sola.

**Ejercicio 11.5** ★★☆. Escribe la verosimilitud marginal de las ocho escuelas con $\tau=0$ y demuestra que el $\hat\mu$ que la maximiza es la media ponderada 7,69.

**Pista.** Con $\tau=0$, $y_j\sim N(\mu,\sigma_j^2)$ por el corolario [Corolario 11.7](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#bay11-marg-normal).

**Solución.** $\log p(y\mid\mu,0)=-\frac12\sum_j(y_j-\mu)^2/\sigma_j^2+\text{cte}$. Derivando, $\sum_j(y_j-\mu)/\sigma_j^2=0$, de donde $\hat\mu=\sum_j(y_j/\sigma_j^2)/\sum_j(1/\sigma_j^2)$. Con los datos, $\sum1/\sigma_j^2=0{,}06034$ y $\sum y_j/\sigma_j^2=0{,}4641$, así que $\hat\mu=7{,}69$.

**Ejercicio 11.6** ★★☆. ¿Por qué en las ocho escuelas el Bayes empírico da $\hat\tau=0$? Relaciónalo con la prueba de homogeneidad, que da $Q=4{,}71$ con 7 grados de libertad.

**Pista.** Bajo $\tau=0$, $E(Q)=J-1=7$. Si los $y_j$ varían menos de lo que sus errores predicen, ¿qué $\tau$ explica mejor esa dispersión?

**Solución.** Con $\tau=0$, la dispersión esperada de los $y_j$ alrededor de $\mu$ es la de sus errores, y $Q$ debería rondar 7. Se observó 4,71: los efectos varían menos de lo que los errores solos ya explicarían. Ningún $\tau>0$ mejora eso, porque solo agrega varianza; la verosimilitud marginal crece al bajar $\tau$ y su máximo está en el borde, $\hat\tau=0$.

**Ejercicio 11.7** ★★★. Demuestra que con previa uniforme en $\tau$ sobre $(0,\infty)$ y $J\ge3$ la posterior [(11.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/11-modelos-jerarquicos.html#eq:bay11-ptau) es propia. Supón $\sigma_j\le\bar\sigma$ para todo $j$.

**Pista.** Acota cada factor para $\tau$ grande: $V_\mu^{1/2}\le(\bar\sigma^2+\tau^2)^{1/2}/\sqrt J$ y $(\sigma_j^2+\tau^2)^{-1/2}\le\tau^{-1}$. Cerca de 0 todo es continuo.

**Solución.** En $[0,1]$ la función de $\tau$ es continua y acotada: su integral es finita. Para $\tau\ge1$, $w_j\ge1/(\bar\sigma^2+\tau^2)$, así que $V_\mu=1/\sum w_j\le(\bar\sigma^2+\tau^2)/J$ y $V_\mu^{1/2}\le(\bar\sigma^2+\tau^2)^{1/2}/\sqrt J$. Cada factor $(\sigma_j^2+\tau^2)^{-1/2}\le\tau^{-1}$ y cada exponencial es $\le1$. El producto queda acotado por $C(\bar\sigma^2+\tau^2)^{1/2}\tau^{-J}\le C'\tau^{1-J}$, integrable en $[1,\infty)$ si $J-1>1$, es decir, si $J\ge3$.

**Ejercicio 11.8** ★★★. En la parametrización no centrada, calcula la densidad conjunta de $(z,\log\tau)$ a priori cuando $\log\tau\sim N(0,1)$ y $z\sim N(0,1)$ son independientes, y la de $(\theta-\mu,\log\tau)$ con $\theta-\mu=\tau z$. Muestra que la segunda tiene un factor $e^{-\log\tau}$ y explica por qué eso produce el embudo.

**Pista.** Cambio de variables $(z,u)\mapsto(x,u)=(e^uz,u)$ con $u=\log\tau$; el jacobiano de la inversa es $e^{-u}$.

**Solución.** La conjunta de $(z,u)$ es $\varphi(z)\varphi(u)$, el producto de normales estándar. Con $x=e^uz$, la inversa es $z=e^{-u}x$ y $|\partial z/\partial x|=e^{-u}$: la densidad de $(x,u)$ es $\varphi(e^{-u}x)\,e^{-u}\varphi(u)$. Para $u$ fijo, $x$ es normal con desviación $e^u$: cuando $u$ baja, la densidad se aprieta contra $x=0$ y crece como $e^{-u}$, el cuello del embudo; cuando sube, se ensancha. En $(z,u)$ no hay nada de eso: es una normal redonda.

## Con la IA

### Prompt para la IA: ¿Agrupo, no agrupo o jerárquico?

```
Te voy a describir mis datos: qué grupos tengo, cuántas observaciones hay en cada uno y qué sé que los distingue. Ayúdame a decidir si son intercambiables, qué covariables de grupo convendría agregar, qué hiperprevia razonable pondría sobre la dispersión entre grupos y si empezaría con la parametrización centrada o la no centrada. Escribe el modelo en PyMC o en la fórmula de Bambi.
```

### Prompt para la IA: Revisa mi cálculo de la contracción

```
Te voy a pasar mi deducción de la posterior de θ_j en el modelo normal jerárquico y del factor B_j = σ_j²/(σ_j² + τ²). Revisa cómo completé el cuadrado y cómo identifiqué la media y la varianza. Señala el primer error sin darme la deducción completa.
```

## La idea clave

Entre un modelo por grupo, que no le presta nada al que tiene pocos datos, y un solo modelo para todos, que borra las diferencias reales, el jerárquico pone a los grupos bajo una distribución común con una dispersión desconocida. La media posterior de cada grupo es un promedio de sus datos y de la media común ponderado por precisiones: la planta 3, con 3 celdas, va casi entera a la media; la 13, con 300, conserva buena parte de su exceso. La dispersión se estima con todos los datos, y el error total baja. El precio es computacional: el embudo de la parametrización centrada hace diverger al muestreador, y la no centrada lo endereza. El Bayes empírico fija la dispersión en su máximo y pierde la incertidumbre sobre ella; el jerárquico completo la integra. **Un modelo jerárquico deja que los datos decidan cuánto se parecen los grupos entre sí.**

## Pruébate

### Pruébate

- **¿Qué supuesto sobre los grupos justifica un modelo jerárquico?**
  Respuesta: Que son intercambiables: antes de ver los datos nada distingue a uno de otro en una dirección conocida.
- **¿Qué pasa con las estimaciones del jerárquico cuando $\tau\to0$ y cuando $\tau\to\infty$?**
  Respuesta: Con $\tau\to0$ todas van a la media común (todo agrupado); con $\tau\to\infty$ cada grupo se queda con su propio dato (sin agrupar).
- **¿Por qué la planta 3 se mueve casi el 100 % hacia la media y la 17 solo el 59 %?**
  Respuesta: Porque el factor de contracción $(a+b)/(a+b+n_j)$ depende de las celdas probadas: 3 frente a 500.
- **¿Por qué la previa $\pi(\tau)\propto1/\tau$ no sirve en un modelo jerárquico?**
  Respuesta: Porque los datos nunca descartan $\tau=0$ y esa previa pone masa infinita cerca de 0: la posterior es impropia.
- **¿Qué es una divergencia y qué indica?**
  Respuesta: Una trayectoria del integrador hamiltoniano cuya energía se dispara; indica una región de la posterior, como el cuello de un embudo, que la cadena no visita bien.
- **¿Qué pierde el Bayes empírico frente al jerárquico completo?**
  Respuesta: La incertidumbre sobre los hiperparámetros: sus intervalos son más angostos de lo que deberían.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la regresión multinivel con postestratificación (MRP) y por qué funciona con encuestas no representativas?
   Pista: busca «multilevel regression and poststratification Xbox poll».
2. ¿Qué son la previa LKJ (de Lewandowski, Kurowicka y Joe) y la descomposición de Cholesky que se usan para matrices de correlación en jerárquicos con pendientes aleatorias?
   Pista: busca «LKJ prior correlation matrix hierarchical varying slopes».
3. ¿Qué hace el método de Efron y Morris con los promedios de bateo y cómo se relaciona con el estimador de James-Stein?
   Pista: busca «Efron Morris 1975 baseball batting averages empirical Bayes».
4. ¿Qué es la previa penalizada por complejidad (PC prior) para la desviación de un efecto aleatorio?
   Pista: busca «penalised complexity priors Simpson Rue».
5. ¿Qué es la reparametrización parcialmente no centrada y cómo se elige su grado?
   Pista: busca «partially non-centered parameterization hierarchical models Papaspiliopoulos».

## Para saber más

### Para saber más

- [Bayesian hierarchical modeling](https://en.wikipedia.org/wiki/Bayesian_hierarchical_modeling) · el modelo jerárquico bayesiano, en inglés
- [Empirical Bayes method](https://en.wikipedia.org/wiki/Empirical_Bayes_method) · el Bayes empírico, en inglés
- [Diagnosing biased inference with divergences](https://www.pymc.io/projects/examples/en/latest/diagnostics_and_criticism/Diagnosing_biased_Inference_with_Divergences.html) · las ocho escuelas en PyMC, centradas y no centradas, en inglés
- [Hamiltonian Monte Carlo for hierarchical models](https://arxiv.org/abs/1312.0906) · Betancourt y Girolami, sobre el embudo y la parametrización no centrada, en inglés
- [Slice sampling](https://arxiv.org/abs/physics/0009028) · Neal (2003), donde aparece el embudo, en inglés
- [Prior distributions for variance parameters in hierarchical models](http://www.stat.columbia.edu/~gelman/research/published/taumain.pdf) · Gelman (2006), sobre las previas de τ, en inglés
- [Stan User's Guide: reparameterization](https://mc-stan.org/docs/stan-users-guide/efficiency-tuning.html) · la parametrización no centrada en Stan, en inglés

---

# Modelos de espacio de estados y el filtro de Kalman

*La resistencia interna de una celda sube con el uso, pero cada medida del banco trae un error de casi 1 mΩ. El filtro de Kalman sigue el valor oculto aplicando la regla de Bayes cada día: la predicción del modelo es la previa, la medida la corrige, y la ganancia dice cuánto pesa cada una. Con q = 0,09 y r = 1, la ganancia se estabiliza en 0,2584 y el nivel filtrado del día 60 queda en 24,3229 mΩ. Este capítulo deduce el filtro, calcula la verosimilitud con los errores de predicción (−97,281), suaviza la serie hacia atrás con Rauch-Tung-Striebel y muestra cómo la misma maquinaria estima los modelos macroeconómicos de los bancos centrales.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html.

El material de Matemática está en proceso de curado: puede tener errores.

Hasta aquí el parámetro era fijo: la tasa de falla $p$ de la fábrica no cambiaba de un lote a otro, y cada dato nuevo solo afinaba la posterior. Este capítulo deja que lo desconocido **se mueva en el tiempo**. La posterior de ayer ya no sirve tal cual como previa de hoy, como en la actualización secuencial del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html): primero hay que empujarla con lo que se sabe de cómo cambia el estado, y recién después corregirla con el dato. Con normales, las dos operaciones se hacen con lápiz y dan el **filtro de Kalman**.

## Ecuación de estado y ecuación de observación

> **Imagínalo así.** Un barco sin sistema de posicionamiento global (*global positioning system*, GPS) navega por estima: sabe a qué velocidad y en qué rumbo va, así que cada hora marca en la carta dónde *debería* estar. Esa marca es cada vez menos segura, porque las corrientes lo desvían. Cuando ve un faro, toma una marcación, que también tiene error, y corrige la posición: si confía mucho en su estima, la mueve poco; si la estima ya está muy vieja, le hace caso al faro. El filtro de Kalman es ese navegante, con la regla de Bayes para decidir cuánto corregir.

**Observación 12.1** (La fábrica). **La fábrica** es Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio que recorre el curso (los datos son ficticios y salen de `celdas.py` con semilla 2026). En este capítulo se mide, una vez al día durante 60 días, la **resistencia interna** de una celda en uso, en miliohmios (mΩ). La resistencia sube a medida que la celda envejece, pero cada medida del banco de pruebas tiene un error de desviación estándar 1 mΩ. Las diez primeras medidas son 18,78; 18,83; 18,30; 18,25; 18,96; 21,08; 19,10; 20,04; 18,49 y 19,81 (conjunto `resistencia`).

La resistencia real del día $t$, llamémosla $\mu_t$, no se observa: se observa $y_t$, la medida. Para seguir a $\mu_t$ hacen falta dos ecuaciones, una que diga cómo cambia el estado de un día al siguiente y otra que diga cómo se relaciona la medida con el estado.

**Definición 12.2** (modelo de espacio de estados lineal y gaussiano). Un **modelo de espacio de estados** (*state-space model*) lineal y gaussiano para un **estado** (*state*) $x_t\in\mathbb R^p$ y una **observación** $y_t\in\mathbb R^k$ es

$$
x_t=G\,x_{t-1}+w_t,\quad w_t\sim N(0,W);\qquad y_t=F\,x_t+v_t,\quad v_t\sim N(0,V),\tag{12.1}
$$

con $x_0\sim N(m_0,C_0)$ y todos los ruidos $w_t$, $v_t$ independientes entre sí y de $x_0$. La primera es la **ecuación de estado** (*state equation*) y la segunda la **ecuación de observación** (*observation equation*). El caso más simple, con $p=k=1$, $G=F=1$, $W=q$ y $V=r$, es el **nivel local** (*local level model*):

$$
\mu_t=\mu_{t-1}+\eta_t,\quad \eta_t\sim N(0,q);\qquad y_t=\mu_t+\varepsilon_t,\quad \varepsilon_t\sim N(0,r).\tag{12.2}
$$

El nivel local es un **paseo aleatorio** (*random walk*) observado con ruido. Para la celda, la fábrica usa $q=0{,}09$ (el nivel se mueve, en un día típico, unos 0,3 mΩ) y $r=1$ (cada medida se equivoca, típicamente, en 1 mΩ), y una previa vaga $\mu_0\sim N(20;\,10^2)$. Los datos se generaron con ese mismo modelo partiendo de $\mu_0=20$, así que aquí se conoce el nivel verdadero y se puede ver qué tan bien lo sigue cada método.

**Un ejemplo y un contraejemplo.** Si el estado es la posición y la velocidad de un carro, $x_t=(\text{posición},\text{velocidad})$, la ecuación $x_t=\begin{pmatrix}1&\Delta\\0&1\end{pmatrix}x_{t-1}+w_t$ dice que la posición avanza velocidad por tiempo, y un GPS que mide solo la posición tiene $F=(1\ \ 0)$: es un modelo de la definición con $p=2$ y $k=1$. En cambio, un sensor que mide el *cuadrado* de la posición, $y_t=x_t^2+v_t$, no es lineal; ahí el filtro de este capítulo ya no es exacto y se usan sus extensiones (el extendido o el *unscented*), que linealizan en cada paso.

*Diagrama: **El modelo como grafo.** Arriba, la cadena de estados ocultos $\mu_0\to\mu_1\to\mu_2\to\cdots\to\mu_{60}$: cada uno es el anterior más un ruido de varianza $q$. Abajo, las medidas $y_1,\dots,y_{60}$, cada una colgando solo de su estado. Dos supuestos se leen en el dibujo: el estado de hoy depende del pasado solo a través del de ayer (es una cadena de Markov) y la medida de hoy no depende de nada más, dado el estado de hoy.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-1))

Esos dos supuestos de independencia condicional son los que hacen posible un cálculo recursivo, que no necesita recordar todo el pasado. Son, además, el primer ejemplo de una **red bayesiana** dinámica: el [cap. 13](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html) estudia en general qué independencias se leen en un grafo dirigido.

*Diagrama: **La celda en 60 días.** Las medidas, en puntos, saltan entre 18 y 25,6 mΩ. El nivel verdadero, discontinuo, apenas se mueve hasta el día 45 y después sube hasta unos 24. El nivel filtrado por Kalman, con su banda del 95 %, sigue al verdadero sin copiar el ruido de cada medida y termina en 24,3229.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-2))

## El filtro de Kalman como regla de Bayes recursiva para normales (deducción)

Escribe $y_{1:t}=(y_1,\dots,y_t)$. Lo que se quiere en cada día es la posterior del estado con todo lo visto hasta ese día, $p(x_t\mid y_{1:t})$, la **distribución de filtrado** (*filtering distribution*). Sale de la de ayer en dos pasos, uno para cada ecuación.

- **Predecir.** Con la ecuación de estado, $p(x_t\mid y_{1:t-1})=\int p(x_t\mid x_{t-1})\,p(x_{t-1}\mid y_{1:t-1})\,dx_{t-1}$. Es la **previa de hoy**.
- **Corregir.** Con la ecuación de observación y la regla de Bayes, $p(x_t\mid y_{1:t})\propto p(y_t\mid x_t)\,p(x_t\mid y_{1:t-1})$. Es la **posterior de hoy**.

En la corrección se usó que $p(y_t\mid x_t,y_{1:t-1})=p(y_t\mid x_t)$: dado el estado, la medida no depende del pasado. Esas dos fórmulas valen para cualquier modelo; lo que hace especial al lineal y gaussiano es que todo se queda normal.

**Teorema 12.3** (filtro de Kalman). En el modelo [(12.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-ee), si $x_{t-1}\mid y_{1:t-1}\sim N(m_{t-1},C_{t-1})$, entonces:

1. (predicción) $x_t\mid y_{1:t-1}\sim N(a_t,R_t)$ con $a_t=G\,m_{t-1}$ y $R_t=G\,C_{t-1}G^\top+W$;
2. (predictiva de la observación) $y_t\mid y_{1:t-1}\sim N(f_t,Q_t)$ con $f_t=F\,a_t$ y $Q_t=F\,R_tF^\top+V$;
3. (corrección) $x_t\mid y_{1:t}\sim N(m_t,C_t)$ con

$$
K_t=R_tF^\top Q_t^{-1},\qquad m_t=a_t+K_t\,(y_t-f_t),\qquad C_t=(I-K_tF)\,R_t.\tag{12.3}
$$

Como $x_0\sim N(m_0,C_0)$, por inducción las tres afirmaciones valen para todo $t\ge1$.

La matriz $K_t$ es la **ganancia de Kalman** (*Kalman gain*) y $v_t=y_t-f_t$ es el **error de predicción** o **innovación** (*innovation*): lo que la medida trae de nuevo frente a lo que se esperaba.

**Demostración · [Teorema 12.3](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-kalman).** La idea es que $(x_t,y_t)$, dado el pasado, es un vector normal, y la posterior es su condicional.

**Predicción.** Dado $y_{1:t-1}$, $x_t=Gx_{t-1}+w_t$ es una transformación lineal del vector normal $(x_{t-1},w_t)$, cuyas componentes son independientes: $x_{t-1}\mid y_{1:t-1}\sim N(m_{t-1},C_{t-1})$ y $w_t\sim N(0,W)$, independiente del pasado. Una transformación lineal de un normal es normal, con media $Gm_{t-1}$ y covarianza $GC_{t-1}G^\top+W$, porque las varianzas de sumandos independientes se suman.

**Conjunta de estado y observación.** Dado $y_{1:t-1}$, $y_t=Fx_t+v_t$ con $v_t$ independiente de $x_t$ y del pasado. Entonces el par $(x_t,y_t)$ es normal (es lineal en el normal $(x_t,v_t)$), con

$$
\begin{pmatrix}x_t\\y_t\end{pmatrix}\Bigm|\,y_{1:t-1}\sim N\!\left(\begin{pmatrix}a_t\\Fa_t\end{pmatrix},\begin{pmatrix}R_t&R_tF^\top\\FR_t&FR_tF^\top+V\end{pmatrix}\right),
$$

porque $\operatorname{Cov}(x_t,y_t)=\operatorname{Cov}(x_t,Fx_t+v_t)=R_tF^\top$. La marginal de $y_t$ es la afirmación 2.

**Corrección.** Para un vector normal partido en $(u,z)$ con medias $(\mu_u,\mu_z)$ y covarianzas $\Sigma_{uu},\Sigma_{uz},\Sigma_{zz}$, la condicional es $u\mid z\sim N(\mu_u+\Sigma_{uz}\Sigma_{zz}^{-1}(z-\mu_z),\ \Sigma_{uu}-\Sigma_{uz}\Sigma_{zz}^{-1}\Sigma_{zu})$, con el complemento de Schur ([Probabilidad, cap. 14](https://aaramirez.github.io/mate-probabilidad/14-normal-multivariante.html)). Con $u=x_t$, $z=y_t$: $\Sigma_{uz}\Sigma_{zz}^{-1}=R_tF^\top Q_t^{-1}=K_t$, la media es $a_t+K_t(y_t-Fa_t)$ y la covarianza $R_t-K_tFR_t=(I-K_tF)R_t$. Esa covarianza también se escribe $R_t-K_tQ_tK_t^\top$, porque $K_tQ_tK_t^\top=R_tF^\top Q_t^{-1}FR_t=K_tFR_t$. Y como $p(x_t\mid y_t,y_{1:t-1})$ es exactamente $p(x_t\mid y_{1:t})$, esa condicional es la distribución de filtrado. $\blacksquare$

∎

En el nivel local todo es escalar y la cuenta se puede hacer sin matrices. Es la misma cuenta de la normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html), con la previa que da la predicción.

**Proposición 12.4** (el nivel local, a mano). En el nivel local [(12.2)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-nivel), con $\mu_{t-1}\mid y_{1:t-1}\sim N(m_{t-1},C_{t-1})$:

$$
\begin{gathered}a_t=m_{t-1},\qquad R_t=C_{t-1}+q,\qquad K_t=\frac{R_t}{R_t+r},\\ m_t=a_t+K_t(y_t-a_t),\qquad \frac1{C_t}=\frac1{R_t}+\frac1r.\end{gathered}\tag{12.4}
$$

La media filtrada es el promedio de la predicción y la medida ponderado por sus precisiones: $m_t=(1-K_t)\,a_t+K_t\,y_t$.

**Demostración · [Proposición 12.4](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-escalar).** La predicción es el teorema con $G=1$, $W=q$. Para la corrección, se completa el cuadrado en el exponente de la posterior, que es proporcional a la previa $N(a_t,R_t)$ por la verosimilitud $N(y_t;\mu_t,r)$:

$$
-\frac{(\mu_t-a_t)^2}{2R_t}-\frac{(y_t-\mu_t)^2}{2r}=-\frac12\Bigl(\frac1{R_t}+\frac1r\Bigr)\mu_t^2+\Bigl(\frac{a_t}{R_t}+\frac{y_t}{r}\Bigr)\mu_t+\text{cte}.
$$

Es el exponente de una normal con precisión $1/C_t=1/R_t+1/r$ y media $m_t=C_t(a_t/R_t+y_t/r)$. Como $C_t=R_tr/(R_t+r)$, los pesos son $C_t/R_t=r/(R_t+r)=1-K_t$ y $C_t/r=R_t/(R_t+r)=K_t$, y $m_t=(1-K_t)a_t+K_ty_t=a_t+K_t(y_t-a_t)$. $\blacksquare$

∎

**Ejemplo 12.5** (los tres primeros días de la celda). Con $m_0=20$, $C_0=100$, $q=0{,}09$ y $r=1$.

**Día 1.** $a_1=20$, $R_1=100{,}09$, $K_1=100{,}09/101{,}09=0{,}9901$. La medida es $18{,}78$, el error de predicción $-1{,}22$ y $m_1=20-0{,}9901\cdot1{,}22=18{,}7921$, con $C_1=0{,}9901$. La previa era tan vaga que la posterior casi copia la medida.

**Día 2.** $a_2=18{,}7921$, $R_2=0{,}9901+0{,}09=1{,}0801$, $K_2=1{,}0801/2{,}0801=0{,}5193$. Con $y_2=18{,}83$, $m_2=18{,}7921+0{,}5193\cdot0{,}0379=18{,}8118$ y $C_2=0{,}5193$.

**Día 3.** $a_3=18{,}8118$, $R_3=0{,}6093$, $K_3=0{,}3786$; con $y_3=18{,}30$ el error es $-0{,}5118$, $m_3=18{,}6180$ y $C_3=0{,}3786$.

En el nivel local con $r=1$ la varianza filtrada y la ganancia coinciden, $C_t=K_t\,r$: es la segunda forma de [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar).

*Diagrama: **Las tres campanas del día 3.** La previa de hoy, $N(18{,}81;\,0{,}61)$; la verosimilitud de la medida, $N(18{,}30;\,1)$, y la posterior, $N(18{,}62;\,0{,}38)$, más angosta que las dos. La flecha va de $a_3$ a $y_3$: la media posterior recorre la fracción $K_3=0{,}3786$ de ese camino. La posterior siempre queda entre las dos y más cerca de la que tiene más precisión.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-4))

> **Laboratorio interactivo: Kalman paso a paso: en cada instante, la campana de la predicción (previa), la de la observación (verosimilitud) y la corregida (posterior), con la ganancia entre ellas**
>
> Avanza día por día con los botones o el deslizador. La gráfica dibuja las tres campanas del día elegido y una flecha que mide la ganancia; abajo, la serie con lo filtrado hasta ese día. La lectura repite la cuenta de [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar) con los números del día y comprueba que las precisiones se suman. Mueve $q$ y $r$: ¿qué pasa con la posterior cuando $r$ es mucho mayor que $R_t$?
>
> Día 1: la previa N(20; 100,09) es casi plana y la posterior se pega a la medida (K ≈ 0,99). Avanza: la previa se angosta, la ganancia baja a 0,2584 y la posterior queda a un cuarto del camino entre la previa y la medida. Sube r y mira cómo la posterior se queda más cerca de la previa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-3

## Predicción, corrección y la ganancia de Kalman

La ganancia resume la negociación entre el modelo y el dato. En el nivel local, $K_t=R_t/(R_t+r)$ está entre 0 y 1: vale casi 1 cuando la predicción es muy incierta frente a la medida ($R_t\gg r$) y casi 0 cuando la medida es muy ruidosa ($r\gg R_t$). Con $K_t=1$ el filtro copia la medida; con $K_t=0$ la ignora.

*Diagrama: **El ciclo predecir-corregir.** ① La posterior de ayer. ② Predecir con la ecuación de estado: la media se queda y la varianza crece en $q$; esa es la previa de hoy. ③ Llega $y_t$: el error de predicción $v_t$ y su varianza $F_t=R_t+r$. ④ La ganancia $K_t=R_t/F_t$. ⑤ Corregir: la media se mueve $K_t$ veces el error y la varianza se encoge por $1-K_t$. Con $t\leftarrow t+1$ se vuelve a empezar. Si el dato falta, se saltan ③ y ④.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-3))

¿Qué pasa con la ganancia a la larga? En el ejemplo bajó de 0,9901 a 0,5193 y 0,3786. No depende de los datos, solo de $q$, $r$ y $C_0$, así que su camino se puede estudiar aparte.

**Proposición 12.6** (ganancia estacionaria del nivel local). En el nivel local con $q>0$, $r>0$ y cualquier $C_0\ge0$, la varianza filtrada $C_t$ converge al único punto fijo positivo de $g(C)=(C+q)\,r/(C+q+r)$,

$$
C^*=\frac{-q+\sqrt{q^2+4qr}}{2},\qquad K^*=\frac{C^*+q}{C^*+q+r}=\frac{C^*}{r}.\tag{12.5}
$$

La ganancia estacionaria solo depende del cociente $\lambda=q/r$: $K^*=(-\lambda+\sqrt{\lambda^2+4\lambda})/2$.

**Demostración · [Proposición 12.6](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-estacionaria).** Por [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar), $C_t=R_tr/(R_t+r)$ con $R_t=C_{t-1}+q$, es decir, $C_t=g(C_{t-1})$. **Punto fijo.** $C=g(C)$ equivale a $C(C+q+r)=(C+q)r$, o sea $C^2+qC-qr=0$, cuya única raíz positiva es $C^*$. **Convergencia.** $g'(C)=r^2/(C+q+r)^2$, que está en $(0,1)$ para $C\ge0$ porque $q>0$; más aún, $g'(C)\le r^2/(q+r)^2=:\rho<1$. Por el teorema del valor medio, $|C_t-C^*|=|g(C_{t-1})-g(C^*)|\le\rho\,|C_{t-1}-C^*|$, y $|C_t-C^*|\le\rho^t|C_0-C^*|\to0$. **Ganancia.** $K^*=R^*/(R^*+r)$ con $R^*=C^*+q$, y como $C^*=R^*r/(R^*+r)=K^*r$, $K^*=C^*/r$. Dividiendo la ecuación del punto fijo entre $r^2$ queda $(C^*/r)^2+\lambda(C^*/r)-\lambda=0$, que da la fórmula en $\lambda$. $\blacksquare$

∎

Para la celda, $\sqrt{0{,}0081+0{,}36}=0{,}6067$ y $C^*=(-0{,}09+0{,}6067)/2=0{,}2584$, así que $K^*=0{,}2584$: en régimen, cada medida nueva pesa una cuarta parte y lo acumulado, tres cuartas partes. Hacia el día 10 la ganancia ya es 0,2599 y desde ahí no cambia en el cuarto decimal. Es un **promedio móvil exponencial** (*exponential moving average*) con peso 0,2584: el filtro de Kalman estacionario del nivel local es exactamente el suavizado exponencial simple de los pronósticos, con el peso elegido por el modelo y no a ojo.

*Diagrama: **La ganancia se estabiliza.** Izquierda: $K_t$ día a día, desde 0,9901 hasta la línea discontinua de 0,2584. Derecha: la recursión $C_t=g(C_{t-1})$ contra la diagonal; la escalera que sale de $C_1=0{,}99$ baja al punto fijo 0,2584 en pocos pasos. La curva es cóncava y está debajo de la diagonal a la derecha del punto fijo: por eso la convergencia es rápida y monótona.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-5))

> **Laboratorio interactivo: Sigue a un objeto con observaciones ruidosas: mueve el ruido del proceso y el de la medición y mira la ganancia de Kalman y la banda de incertidumbre**
>
> Elige la celda de la fábrica o un objeto simulado (un nivel local con $q=0{,}09$ y $r=1$; «Otra semilla» cambia la trayectoria y muestra la semilla). Mueve las varianzas que el filtro *cree* que tienen el proceso y la medición. La gráfica dibuja las medidas, el nivel verdadero, el filtrado con su banda y, abajo, la ganancia día a día con su valor estacionario. La lectura da $K^*$, el ancho final de la banda, la log-verosimilitud y el error frente al nivel verdadero. Duplica $q$ y $r$ a la vez: ¿cambia la ganancia?, ¿y la banda?
>
> Lleva q casi a cero: el filtro se vuelve el promedio de todo lo visto y no sigue la subida del final. Súbelo mucho: la ganancia se acerca a 1 y el filtro copia cada medida con su ruido. Lo que importa es el cociente q/r.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-1

Un detalle útil: si un día no hay medida, el paso de corrección simplemente no se hace, $m_t=a_t$ y $C_t=R_t$, y la varianza crece $q$ por cada día de hueco. Con la celda, si se borran los días 20 a 29, la varianza pasa de 0,2584 a $0{,}2584+10\cdot0{,}09=1{,}1584$ el día 29, y al volver los datos baja a 0,5552 el día 30 y a 0,2686 el día 35. Pronosticar es lo mismo: filtrar con los datos futuros «faltantes».

> **Laboratorio interactivo: Datos faltantes: borra observaciones de la serie y mira la banda del estado abrirse en el hueco y cerrarse al volver los datos**
>
> Toca cualquier punto para borrarlo o devolverlo, o usa los botones: un hueco de diez días, los últimos diez (eso es pronosticar) o uno de cada tres. La banda del filtrado se abre en cada hueco y la media se queda quieta; la línea del suavizado, en cambio, cruza el hueco uniendo los dos lados. La lectura da el día con la banda más ancha, la ganancia al volver los datos y la log-verosimilitud con las medidas que quedan.
>
> Toca o haz clic en cualquier punto para borrarlo o devolverlo. En un hueco el filtro solo predice: la media se queda quieta y la varianza crece q por día. Al volver los datos, la primera medida pesa mucho (la ganancia sube) y la banda se cierra en pocos días.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-5

## La verosimilitud por descomposición del error de predicción

Si $q$ y $r$ no se conocen, hay que estimarlos, y para eso hace falta la verosimilitud $p(y_{1:n}\mid q,r)$, con los estados integrados. Integrar 60 estados a mano sería imposible; el filtro lo hace de paso.

**Teorema 12.7** (descomposición del error de predicción). En el modelo [(12.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-ee) con parámetros $\theta$ (las matrices $G,F,W,V$ y la previa de $x_0$),

$$
\begin{aligned}\log p(y_{1:n}\mid\theta)&=\sum_{t=1}^n\log p(y_t\mid y_{1:t-1},\theta)\\&=-\frac12\sum_{t=1}^n\Bigl[k\log(2\pi)+\log\det Q_t+v_t^\top Q_t^{-1}v_t\Bigr],\end{aligned}\tag{12.6}
$$

donde $v_t=y_t-f_t$ y $Q_t$ son el error de predicción y su covarianza que calcula el filtro. En el nivel local, $Q_t=F_t=R_t+r$ y cada término es $-\frac12[\log(2\pi F_t)+v_t^2/F_t]$.

**Demostración · [Teorema 12.7](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-dep).** La primera igualdad es la regla de la cadena para densidades: $p(y_{1:n})=p(y_1)\,p(y_2\mid y_1)\cdots p(y_n\mid y_{1:n-1})$, con $p(y_1\mid y_{1:0})=p(y_1)$. Por la afirmación 2 del [Teorema 12.3](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-kalman), cada factor es la densidad normal $N(y_t;f_t,Q_t)$ en $\mathbb R^k$, cuyo logaritmo es $-\frac12[k\log2\pi+\log\det Q_t+(y_t-f_t)^\top Q_t^{-1}(y_t-f_t)]$. Sumando sale [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep). $\blacksquare$

∎

Es la misma idea del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html): la verosimilitud marginal es el producto de las predictivas secuenciales. Aquí los estados son los «parámetros» integrados y el filtro hace la integral. Para la celda, con $q=0{,}09$ y $r=1$, la suma de los 60 términos es $\log p(y_{1:60})=-97{,}281$. El primer término, $-\frac12[\log(2\pi\cdot101{,}09)+1{,}22^2/101{,}09]=-3{,}234$, es grande porque la previa vaga predice mal el primer día.

*Diagrama: **Los errores de predicción y su banda.** Las 60 innovaciones $v_t$ con la banda $\pm1{,}96\sqrt{F_t}$. El primero cae en una banda enorme; después la banda queda en $\pm2{,}28$. Si el modelo es correcto, las innovaciones son independientes y normales: unas 3 de 60 deberían salirse. Se salen 5, y varias son del final, cuando el nivel sube más rápido de lo que $q=0{,}09$ prevé: la verosimilitud lo cobra.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-6))

Con la verosimilitud en la mano, $q$ se puede estimar por máxima verosimilitud o con Bayes. Fijando $r=1$, la curva $\ell(q)=\log p(y_{1:60}\mid q)$ tiene su máximo en $\hat q=0{,}169$, con $\ell=-96{,}409$; estimando los dos, el máximo está en $\hat q=0{,}1829$ y $\hat r=0{,}8579$, con $\ell=-96{,}187$. Los datos piden un nivel algo más movedizo que el 0,09 de la fábrica, por la subida del final.

> **Laboratorio interactivo: Verosimilitud por error de predicción: mueve la varianza del ruido y mira la log-verosimilitud dibujar su curva y su máximo**
>
> Mueve $q$ y $r$. Arriba, la curva $\ell(q)$ con $r$ fijo, su máximo y el punto del $q$ elegido; abajo, los 60 errores de predicción con su banda, en el color de la previa los que se salen. La lectura parte $\ell$ en sus dos piezas: $-\frac12\sum\log(2\pi F_t)$, que castiga las bandas anchas, y $-\frac12\sum v_t^2/F_t$, que castiga los errores grandes. El máximo es el punto donde las dos se equilibran.
>
> Cada punto de la curva es una pasada completa del filtro: la suma de los 60 términos −½[log(2πFₜ) + vₜ²/Fₜ]. Con q chico los errores del final se salen de la banda (el filtro no sigue la subida); con q grande la banda se ensancha y cada término paga el log Fₜ.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-4

## Suavizado de Rauch-Tung-Striebel

El filtrado del día 30 usa los días 1 a 30. Pero cuando la serie ya terminó, la mejor estimación del día 30 usa también los días 31 a 60: es la **distribución de suavizado** (*smoothing distribution*) $p(x_t\mid y_{1:n})$. Rauch, Tung y Striebel (1965) dieron la recursión que la calcula hacia atrás, reusando lo que guardó el filtro.

**Proposición 12.8** (suavizado de Rauch-Tung-Striebel). Sea $x_t\mid y_{1:n}\sim N(s_t,S_t)$, con $s_n=m_n$ y $S_n=C_n$. Para $t=n-1,\dots,1$,

$$
\begin{gathered}J_t=C_tG^\top R_{t+1}^{-1},\qquad s_t=m_t+J_t\,(s_{t+1}-a_{t+1}),\\ S_t=C_t+J_t\,(S_{t+1}-R_{t+1})\,J_t^\top.\end{gathered}\tag{12.7}
$$

**Demostración · [Proposición 12.8](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#bay12-rts).** La idea es condicionar en el estado de mañana, que resume todo el futuro. **Paso 1.** Dado $x_{t+1}$, el estado $x_t$ no depende de $y_{t+1:n}$: en el grafo, el futuro solo se conecta con $x_t$ a través de $x_{t+1}$. Así que $p(x_t\mid x_{t+1},y_{1:n})=p(x_t\mid x_{t+1},y_{1:t})$. **Paso 2.** Dado $y_{1:t}$, el par $(x_t,x_{t+1})$ es normal con medias $(m_t,a_{t+1})$, covarianzas $C_t$ y $R_{t+1}$ y $\operatorname{Cov}(x_t,x_{t+1})=\operatorname{Cov}(x_t,Gx_t+w_{t+1})=C_tG^\top$. La condicional normal da $x_t\mid x_{t+1},y_{1:t}\sim N(m_t+J_t(x_{t+1}-a_{t+1}),\ C_t-J_tR_{t+1}J_t^\top)$. **Paso 3.** Se promedia sobre $x_{t+1}\mid y_{1:n}\sim N(s_{t+1},S_{t+1})$. Por la esperanza total, $s_t=m_t+J_t(s_{t+1}-a_{t+1})$. Por la varianza total, $S_t=C_t-J_tR_{t+1}J_t^\top+J_tS_{t+1}J_t^\top$, que es [(12.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-rts). La mezcla de normales con media lineal en $x_{t+1}$ y varianza fija, con $x_{t+1}$ normal, es normal. $\blacksquare$

∎

En el nivel local, $J_t=C_t/R_{t+1}$. Para la celda, la varianza suavizada baja a 0,1483 en el medio de la serie, contra 0,2584 de la filtrada: tener datos a los dos lados vale casi como duplicar la información. En el último día coinciden, porque no hay futuro. Frente al nivel verdadero, el error cuadrático medio de las medidas crudas es 1,04 mΩ; el del filtrado, 0,66, y el del suavizado, 0,42.

*Diagrama: **Filtrado contra suavizado.** Arriba, los dos niveles junto al verdadero: el suavizado es más liso y «ve venir» la subida del final, porque usa los días que siguen. Abajo, sus varianzas: la filtrada se queda en 0,2584 y la suavizada baja a 0,1483 en el medio y sube a 0,2584 en el último día.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-8))

> **Laboratorio interactivo: Filtrado frente a suavizado sobre la misma serie**
>
> Enciende o apaga cada banda y mueve $q$. El deslizador del día marca un instante: la lectura compara lo que sabía el filtro ese día con lo que dice el suavizado al final, con sus varianzas. Abajo, las dos varianzas día a día. Ve al día 45 y compara los dos niveles con el verdadero. ¿En qué día el suavizado no puede ganarle al filtrado?
>
> El filtrado del día t solo sabe lo que pasó hasta el día t; el suavizado sabe los 60 días. Mira el día 45: el filtrado todavía no «cree» la subida, el suavizado ya la ve venir. En el día 60 coinciden: no hay futuro que agregar.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-lab-2

### Práctica (en la terminal): El filtro de Kalman en NumPy y en statsmodels

Vas a programar el filtro y el suavizado del nivel local en NumPy y a comparar sus números con los de `statsmodels.tsa.UnobservedComponents`. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
```

1. Guarda este programa como `kalman_nivel.py` en la carpeta.

```
"""El filtro de Kalman del nivel local en NumPy, comparado con statsmodels.

Uso: python kalman_nivel.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import warnings

import matplotlib.pyplot as plt
import numpy as np
import statsmodels.api as sm
from celdas import cargar

warnings.filterwarnings("ignore")
d = cargar("resistencia")
y = d["medida"].to_numpy()
q, r = 0.09, 1.0          # varianzas del ruido del nivel y de la medición
m0, C0 = 20.0, 100.0      # previa del nivel en el día 0: N(20; 10²)

def kalman(y, q, r, m0, C0):
    """Filtro de Kalman del nivel local: devuelve a, R (predichos), m, C (filtrados) y la log-verosimilitud."""
    n = len(y)
    a, R, m, C = (np.empty(n) for _ in range(4))
    mt, Ct, ll = m0, C0, 0.0
    for t in range(n):
        a[t], R[t] = mt, Ct + q                 # predicción: la previa del día t
        F = R[t] + r                            # varianza del error de predicción
        v = y[t] - a[t]                         # error de predicción (innovación)
        ll += -0.5 * (np.log(2 * np.pi * F) + v**2 / F)
        K = R[t] / F                            # ganancia de Kalman
        mt, Ct = a[t] + K * v, (1 - K) * R[t]   # corrección: la posterior del día t
        m[t], C[t] = mt, Ct
    return a, R, m, C, ll

def rts(a, R, m, C):
    """Suavizado de Rauch-Tung-Striebel, de atrás hacia adelante."""
    s, S = m.copy(), C.copy()
    for t in range(len(m) - 2, -1, -1):
        J = C[t] / R[t + 1]
        s[t] = m[t] + J * (s[t + 1] - a[t + 1])
        S[t] = C[t] + J**2 * (S[t + 1] - R[t + 1])
    return s, S

a, R, m, C, ll = kalman(y, q, r, m0, C0)
s, S = rts(a, R, m, C)
print(f"NumPy:       nivel filtrado final {m[-1]:.4f}, varianza {C[-1]:.4f}, log-verosimilitud {ll:.3f}")

# statsmodels con la misma previa: el estado inicial de statsmodels es el del día 1, N(20; 100 + q)
mod = sm.tsa.UnobservedComponents(y, level="llevel", loglikelihood_burn=0)
mod.ssm.initialize_known(np.array([m0]), np.array([[C0 + q]]))
res = mod.smooth([r, q])  # parámetros en el orden de mod.param_names: sigma2.irregular, sigma2.level
print(f"statsmodels: nivel filtrado final {res.filtered_state[0, -1]:.4f}, "
      f"varianza {res.filtered_state_cov[0, 0, -1]:.4f}, log-verosimilitud {res.llf:.3f}")
print("Diferencia máxima, filtrado:", np.abs(res.filtered_state[0] - m).max())
print("Diferencia máxima, suavizado:", np.abs(res.smoothed_state[0] - s).max())

# Lo que hace statsmodels si no se le dice nada: previa difusa y sin el primer día en la verosimilitud
por_omision = sm.tsa.UnobservedComponents(y, level="llevel")
r0 = por_omision.smooth([r, q])
print(f"Por omisión (difusa): nivel final {r0.filtered_state[0, -1]:.4f}, log-verosimilitud {r0.llf:.3f}")
ajuste = por_omision.fit(disp=False)
print("Máxima verosimilitud:", {k: round(float(v), 4) for k, v in zip(por_omision.param_names, ajuste.params)},
      f"log-verosimilitud {ajuste.llf:.3f}")

dias = d["dia"]
plt.plot(dias, y, "o", ms=3, color="gray", label="medida")
plt.plot(dias, d["nivel_verdadero"], "k--", lw=1, label="nivel verdadero")
plt.plot(dias, m, label="filtrado")
plt.fill_between(dias, m - 1.96 * np.sqrt(C), m + 1.96 * np.sqrt(C), alpha=0.2)
plt.plot(dias, s, label="suavizado (RTS)")
plt.xlabel("día")
plt.ylabel("resistencia interna (mΩ)")
plt.legend()
plt.title("Nivel local con q = 0,09 y r = 1")
plt.savefig("kalman_nivel.png", dpi=120)
plt.show()
```

2. Ejecútalo (tarda unos segundos):

```
python kalman_nivel.py
```

**Qué observar:** las dos primeras líneas coinciden: nivel filtrado final 24,3229, varianza 0,2584 y log-verosimilitud −97,281, y las diferencias máximas del filtrado y del suavizado son del orden de $10^{-9}$. Para que coincidan hubo que decirle dos cosas a statsmodels. Su estado inicial es el del día 1, no el del día 0, así que la previa equivalente es $N(20;\,100{,}09)$. Y por omisión deja fuera de la verosimilitud el primer día (`loglikelihood_burn=1`), porque usa una previa **difusa aproximada** (varianza $10^6$): así, con los mismos $q$ y $r$, el nivel final es el mismo, 24,3229 (la previa se olvida en pocos días), pero la log-verosimilitud es −94,052, que no incluye el término de −3,234 del día 1. Con `fit()`, statsmodels además estima las dos varianzas por máxima verosimilitud: $r=0{,}8578$ y $q=0{,}183$, con log-verosimilitud −92,956. Son los valores que pide la subida del final, no los $0{,}09$ y $1$ de la fábrica, y la log-verosimilitud de nuevo omite el primer día. La gráfica muestra el filtrado con su banda y el suavizado, más liso.

## Estimación bayesiana de modelos macroeconómicos de equilibrio general: previas y posteriores de sus parámetros

Los bancos centrales usan **modelos dinámicos estocásticos de equilibrio general** (*dynamic stochastic general equilibrium*, DSGE): sistemas de ecuaciones en los que hogares, empresas y banco central deciden con expectativas sobre el futuro, sujetos a choques de productividad, de demanda o de política. La macroeconomía de esos modelos es de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html) (en preparación); aquí interesa su estadística, que es la de este capítulo.

La receta, que Smets y Wouters (2003, 2007) popularizaron y que hoy se usa en muchos bancos centrales, tiene cuatro piezas:

1. **De modelo a espacio de estados.** El modelo se linealiza alrededor de su equilibrio y se resuelve; la solución es de la forma $x_t=G(\theta)x_{t-1}+w_t$, con matrices que dependen de los parámetros estructurales $\theta$ (paciencia de los hogares, rigidez de precios, reacción del banco central a la inflación). Las series observadas (producto, inflación, tasa de interés) son $y_t=F\,x_t+v_t$.
2. **Verosimilitud con Kalman.** Para cada $\theta$, el filtro da $\log p(y_{1:n}\mid\theta)$ por [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep).
3. **Previas.** Cada parámetro recibe una previa con lo que se sabe de estudios microeconómicos y de otros países: betas para los que viven en $(0,1)$, gammas o gammas inversas para las varianzas, normales para las elasticidades. Las previas no son un adorno: con 20 o 30 parámetros y unas pocas series trimestrales, varios parámetros están mal identificados por la verosimilitud sola, y la previa los ancla. Comparar la previa con la posterior de cada parámetro dice cuáles aprendió de los datos.
4. **Posterior con Monte Carlo por cadenas de Markov** (*Markov chain Monte Carlo*, MCMC). Se busca la moda de $\log p(y\mid\theta)+\log\pi(\theta)$, se aproxima la curvatura ahí (como la aproximación de Laplace del [cap. 5](https://aaramirez.github.io/mate-estadistica-bayesiana/05-intervalos-creibles.html)) y se corre un Metropolis de paseo aleatorio con propuestas de esa forma (el algoritmo es de [Simulación](https://aaramirez.github.io/mate-simulacion/temario.html); su diagnóstico, del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html)). Cada paso de la cadena cuesta una pasada del filtro.

*Diagrama: **Cómo se estima un DSGE con Bayes.** ① El modelo con expectativas y parámetros $\theta$; ② linealizar y resolver, que deja un espacio de estados $x_t=G(\theta)x_{t-1}+w_t$; ③ el filtro de Kalman da $\log p(y\mid\theta)$; ④ se multiplica por la previa; ⑤ se busca la moda; ⑥ Metropolis de paseo aleatorio alrededor de la moda; ⑦ posterior de $\theta$ y verosimilitud marginal, para comparar con un modelo rival. Arriba a la derecha, la versión en pequeño de este capítulo: $\theta=q$ en el nivel local.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-10))

**Ejemplo 12.9** (la receta, en pequeño, con la celda). Toma $\theta=q$, deja $r=1$ y dale a $q$ una previa $\text{Gamma}(2,\,20)$ (forma y tasa): media 0,10 y moda 0,05, un nivel que se mueve «unas décimas por día». La posterior es $\pi(q\mid y)\propto p(y_{1:60}\mid q)\,\pi(q)$, con la verosimilitud del filtro. En una dimensión no hace falta MCMC: una malla fina de 6000 puntos en $(0;\,1{,}5]$ basta. La posterior tiene moda 0,1215, media 0,1476 e intervalo creíble del 95 % de colas iguales $(0{,}0663;\,0{,}2800)$; la probabilidad posterior de que $q$ supere el 0,09 de la fábrica es 0,874. La previa tiraba hacia valores chicos y los datos hacia el máximo de verosimilitud, 0,169: la moda posterior queda entre los dos, como siempre.

*Diagrama: **Verosimilitud y posterior de $q$.** Izquierda: la log-verosimilitud del nivel local como función de $q$ con $r=1$, con su máximo en 0,169 ($-96{,}409$) y el punto $q=0{,}09$ ($-97{,}281$). Derecha: la previa $\text{Gamma}(2,20)$ y la posterior, más angosta y corrida a la derecha, con media 0,1476 e intervalo $(0{,}0663;\,0{,}2800)$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-7))

Con 30 parámetros en lugar de uno la malla es imposible, y por eso Dynare (que corre en Octave o MATLAB) hace la búsqueda de la moda y el Metropolis por su cuenta, a partir de un archivo con las ecuaciones del modelo y las previas. Los diagnósticos de la cadena son los mismos de siempre: trazas, $\hat R$ y tamaño efectivo.

## Comparar modelos dinámicos con la verosimilitud marginal frente a un VAR (el VAR está en Econometría)

Con los parámetros fijos, [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep) ya es una **verosimilitud marginal** (evidencia) en el sentido del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html): los estados están integrados. Cuando los parámetros también son inciertos, la evidencia del modelo $M$ integra además sobre ellos, $m(y\mid M)=\int p(y\mid\theta,M)\,\pi(\theta\mid M)\,d\theta$, y dos modelos se comparan con el factor de Bayes.

**Ejemplo 12.10** (¿se mueve la resistencia?). Compara $M_0$: el nivel es constante ($q=0$), contra $M_1$: el nivel local con $q\sim\text{Gamma}(2,20)$, ambos con $r=1$ y la previa $N(20;10^2)$. Con $q=0$ el filtro da $\log m_0=-174{,}298$: un nivel fijo no puede explicar la subida final. Integrando la verosimilitud contra la previa de $q$ en la malla del ejemplo anterior, $\log m_1=-97{,}296$, muy cerca de la log-verosimilitud en $q=0{,}09$. El factor de Bayes es $\log B_{10}=77{,}0$: la evidencia de que la resistencia se mueve es abrumadora.

En macroeconomía, el rival natural de un DSGE es un **vector autorregresivo** (*vector autoregression*, VAR), $y_t=c+A_1y_{t-1}+\dots+A_py_{t-p}+e_t$, que no trae teoría económica: solo dice que cada serie depende de los rezagos de todas. Un VAR con muchas series y rezagos tiene cientos de coeficientes, y su versión bayesiana usa previas que los encogen hacia un paseo aleatorio, como la de Minnesota (Litterman, 1986); con previas conjugadas de ese tipo, su verosimilitud marginal tiene fórmula cerrada. La pregunta «¿la teoría del DSGE ayuda a pronosticar, o un VAR flexible lo hace mejor?» se responde comparando $\log m(y)$ de los dos con los mismos datos: Smets y Wouters (2007) encontraron que su modelo competía en verosimilitud marginal con VAR bayesianos de la misma dimensión. Como siempre con la evidencia, la comparación es sensible a las previas, y el [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html) explica por qué: la paradoja de Lindley también vive aquí. Los VAR y su identificación son de [Econometría](https://aaramirez.github.io/mate-econometria/temario.html); los modelos autorregresivos integrados de medias móviles (*autoregressive integrated moving average*, ARIMA) y el espacio de estados clásico, de [Series de tiempo](https://aaramirez.github.io/mate-series-de-tiempo/temario.html).

> **En la práctica.** **Kalman en el bolsillo, en el carro y en la batería.** El filtro nació para la navegación: Kalman lo publicó en 1960 y la NASA lo usó en la computadora de guía de las misiones Apolo para combinar la navegación inercial con las medidas desde tierra. Hoy está en cada receptor GPS, en los teléfonos que mezclan el acelerómetro con el giroscopio, en los robots y en los drones. En una batería, el **sistema de gestión de baterías** (*battery management system*, BMS) estima el **estado de carga** (*state of charge*, SoC), que no se mide directo: la ecuación de estado cuenta la carga que entra y sale (el conteo de culombios) y la de observación relaciona el voltaje en bornes con el estado de carga y la resistencia interna; como esa relación no es lineal, se usa el filtro de Kalman **extendido**, que linealiza en cada paso (Plett, 2004). La resistencia interna de este capítulo es, de hecho, uno de los estados que esos sistemas siguen para medir el envejecimiento. En el software estadístico, el filtro está en `statsmodels.tsa.UnobservedComponents` y `statsmodels.tsa.statespace`, en el paquete `KFAS` de R y en `pykalman`; para los DSGE, en Dynare.

*Diagrama: **El filtro dentro del BMS.** A la izquierda, la batería con sus sensores de corriente, voltaje y temperatura. En el centro, el modelo de espacio de estados: la ecuación de estado cuenta la carga y la de observación da el voltaje a partir de la curva de voltaje en circuito abierto (*open circuit voltage*, OCV) menos la caída en la resistencia interna $R_0$. El filtro de Kalman extendido combina las dos y entrega el estado de carga con su incertidumbre, que usan el indicador de autonomía, el control de carga y las alarmas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#12-diagrama-9))

## Ejercicios

**Ejercicio 12.1** ★☆☆. Con $q=0{,}09$ y $r=1$, el filtro de la celda da $m_9=19{,}2065$ y $C_9=0{,}2611$. Calcula $a_{10}$, $R_{10}$, $K_{10}$, $m_{10}$ y $C_{10}$ con la medida $y_{10}=19{,}81$.

**Pista.** $a_{10}=m_9$, $R_{10}=C_9+q$ y $K_{10}=R_{10}/(R_{10}+r)$.

**Solución.** $a_{10}=19{,}2065$, $R_{10}=0{,}3511$, $K_{10}=0{,}3511/1{,}3511=0{,}2599$, $m_{10}=19{,}2065+0{,}2599\cdot(19{,}81-19{,}2065)=19{,}2065+0{,}1569=19{,}3634$ y $C_{10}=(1-0{,}2599)\cdot0{,}3511=0{,}2599$.

**Ejercicio 12.2** ★☆☆. Calcula la ganancia estacionaria del nivel local con $q=0{,}25$ y $r=1$, y con $q=2{,}5$ y $r=10$. ¿Por qué salen iguales?

**Pista.** Usa [(12.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-estacionaria) en la forma con $\lambda=q/r$.

**Solución.** En los dos casos $\lambda=0{,}25$: $K^*=(-0{,}25+\sqrt{0{,}0625+1})/2=(-0{,}25+1{,}0308)/2=0{,}3904$. La ganancia depende solo del cociente: multiplicar las dos varianzas por lo mismo cambia el ancho de las bandas, no el peso de cada medida.

**Ejercicio 12.3** ★★☆. Demuestra que en el nivel local con $q=0$ y previa $N(m_0,C_0)$, el filtro da la posterior normal-normal del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) para una media constante: $1/C_t=1/C_0+t/r$ y $m_t=C_t(m_0/C_0+\sum_{s\le t}y_s/r)$. ¿Qué pasa con la ganancia cuando $t\to\infty$?

**Pista.** Con $q=0$, $R_t=C_{t-1}$; usa la forma en precisiones de [(12.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-escalar) e inducción.

**Solución.** Con $q=0$, $1/C_t=1/R_t+1/r=1/C_{t-1}+1/r$, y por inducción $1/C_t=1/C_0+t/r$. Para la media, $m_t/C_t=a_t/R_t+y_t/r=m_{t-1}/C_{t-1}+y_t/r$, y por inducción $m_t/C_t=m_0/C_0+\sum_{s\le t}y_s/r$. La ganancia es $K_t=C_t/r=1/(r/C_0+t)\to0$: con un nivel fijo, cada medida nueva pesa cada vez menos, como en un promedio. Por eso un filtro con $q=0$ no puede seguir la subida de la celda.

**Ejercicio 12.4** ★★☆. Demuestra que en el nivel local $C_t<\min(R_t,r)$ para todo $t$: la posterior es más precisa que la previa y que la medida sola.

**Pista.** $1/C_t=1/R_t+1/r$.

**Solución.** Como $1/C_t=1/R_t+1/r$ con los dos sumandos positivos, $1/C_t>1/R_t$ y $1/C_t>1/r$, es decir, $C_t<R_t$ y $C_t<r$.

**Ejercicio 12.5** ★★☆. Si faltan las medidas de los días $t+1,\dots,t+k$, demuestra que $m_{t+k}=m_t$ y $C_{t+k}=C_t+kq$. Con $C_{19}=0{,}2584$ y $q=0{,}09$, ¿cuál es la varianza el día 29 si faltan los días 20 a 29?

**Pista.** Sin dato, el paso de corrección no se hace: $m_s=a_s$ y $C_s=R_s$.

**Solución.** Sin dato, $m_s=a_s=m_{s-1}$ y $C_s=R_s=C_{s-1}+q$; por inducción, $m_{t+k}=m_t$ y $C_{t+k}=C_t+kq$. El día 29: $0{,}2584+10\cdot0{,}09=1{,}1584$, y la banda del 95 % es $\pm1{,}96\sqrt{1{,}1584}=\pm2{,}11$ mΩ.

**Ejercicio 12.6** ★★☆. Comprueba con [(12.6)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-dep) que el primer término de la log-verosimilitud de la celda es $-3{,}234$, y explica con eso la diferencia entre −97,281 y la log-verosimilitud que da statsmodels con su inicialización difusa por omisión, −94,052.

**Pista.** El día 1, $v_1=18{,}78-20$ y $F_1=100{,}09+1$.

**Solución.** $-\frac12[\log(2\pi\cdot101{,}09)+1{,}22^2/101{,}09]=-\frac12[6{,}4539+0{,}0147]=-3{,}234$. Los otros 59 términos suman $-97{,}281+3{,}234=-94{,}047$. statsmodels, por omisión, no cuenta el primer día (lo «quema» porque con una previa difusa su término no significa nada) y usa una previa de varianza $10^6$ en lugar de 100, que cambia un poco los días 2 y 3: por eso da −94,052 y no −94,047.

**Ejercicio 12.7** ★★★. Demuestra que la varianza suavizada nunca supera a la filtrada: $S_t\le C_t$ en el nivel local.

**Pista.** Por inducción hacia atrás: $S_n=C_n\le R_n$. Si $S_{t+1}\le C_{t+1}$, compara $S_{t+1}$ con $R_{t+1}$.

**Solución.** Por [(12.7)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-rts), $S_t=C_t+J_t^2(S_{t+1}-R_{t+1})$, así que basta ver que $S_{t+1}\le R_{t+1}$. Para $t+1=n$, $S_n=C_n<R_n$ por el ejercicio 4. Si $S_{t+1}\le C_{t+1}$ (hipótesis inductiva hacia atrás), entonces $S_{t+1}\le C_{t+1}<R_{t+1}$, y $S_t\le C_t$. La igualdad solo ocurre en $t=n$.

**Ejercicio 12.8** ★★★. El **modelo de tendencia lineal local** tiene nivel $\mu_t$ y pendiente $\beta_t$: $\mu_t=\mu_{t-1}+\beta_{t-1}+\eta_t$, $\beta_t=\beta_{t-1}+\zeta_t$, $y_t=\mu_t+\varepsilon_t$. Escríbelo en la forma [(12.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html#eq:bay12-ee) y di qué cambiaría en el filtro para la celda si la fábrica creyera que la resistencia sube a ritmo constante.

**Pista.** El estado es $x_t=(\mu_t,\beta_t)^\top$.

**Solución.** $G=\begin{pmatrix}1&1\\0&1\end{pmatrix}$, $F=(1\ \ 0)$, $W=\operatorname{diag}(q_\mu,q_\beta)$ y $V=r$. La predicción $a_t=Gm_{t-1}$ ahora suma la pendiente estimada al nivel: después de algunos días de subida, el filtro predice que seguirá subiendo y no se queda atrás como el nivel local. En statsmodels es `level="lltrend"`.

**Ejercicio 12.9** ★★★. Demuestra que el filtro de Kalman estacionario del nivel local es un suavizado exponencial: $a_{t+1}=K^*y_t+(1-K^*)\,a_t$. ¿Qué peso usaría el suavizado exponencial «óptimo» para la celda?

**Pista.** En el nivel local $a_{t+1}=m_t$.

**Solución.** $a_{t+1}=m_t=a_t+K^*(y_t-a_t)=K^*y_t+(1-K^*)a_t$, que es la recursión del suavizado exponencial simple con peso $K^*$. Para la celda, $K^*=0{,}2584$. Así, el suavizado exponencial es óptimo (en error cuadrático) exactamente cuando los datos vienen de un nivel local, y su peso lo fija $q/r$.

## Con la IA

### Prompt para la IA: ¿Qué modelo de espacio de estados le pongo?

```
Te voy a describir una serie que mido con ruido (qué es, cada cuánto la mido, qué sé de cómo cambia). Ayúdame a escribirla como modelo de espacio de estados: qué es el estado, las matrices G, F, W y V, qué previa poner al estado inicial y cuáles varianzas convendría estimar. Dime también cómo comprobaría con los errores de predicción si el modelo está bien.
```

### Prompt para la IA: Revisa mi deducción del filtro de Kalman

```
Te voy a pasar mi deducción del paso de corrección del filtro de Kalman en el caso escalar, completando el cuadrado en la posterior. Revisa los pasos y señala el primer error sin darme la deducción completa. Después, pídeme que la generalice al caso matricial con la condicional de la normal multivariante.
```

## La idea clave

Un modelo de espacio de estados separa lo que se quiere saber, un estado que se mueve, de lo que se observa, una medida con ruido. El filtro de Kalman aplica la regla de Bayes una vez por cada dato: predice con la ecuación de estado, y esa predicción es la previa; corrige con la medida, y la posterior es el promedio de las dos ponderado por sus precisiones. La ganancia dice cuánto pesa la medida nueva y, en el nivel local, se estabiliza en un valor que solo depende de $q/r$: 0,2584 para la celda. De paso, el filtro calcula la verosimilitud como suma de errores de predicción, con la que se estiman las varianzas o, con previas, los parámetros de un modelo macroeconómico entero; y el suavizado de Rauch-Tung-Striebel vuelve hacia atrás para usar también el futuro. **Filtrar es aplicar Bayes en cada paso: la predicción es la previa y la observación la corrige.**

## Pruébate

### Pruébate

- **¿Qué es la previa del día $t$ en el filtro de Kalman?**
  Respuesta: La predicción $N(a_t,R_t)$ que sale de empujar la posterior del día anterior con la ecuación de estado.
- **¿Entre qué valores está la ganancia del nivel local y qué significa cada extremo?**
  Respuesta: Entre 0 y 1: con 1 el filtro copia la medida y con 0 la ignora.
- **¿De qué depende la ganancia estacionaria del nivel local?**
  Respuesta: Solo del cociente $q/r$.
- **¿Qué hace el filtro un día sin medida?**
  Respuesta: Solo predice: la media no cambia y la varianza crece en $q$.
- **¿Por qué la log-verosimilitud se puede escribir como suma de errores de predicción?**
  Respuesta: Por la regla de la cadena: la conjunta es el producto de las predictivas de cada dato dado el pasado, y cada una es la normal $N(f_t,Q_t)$ que calcula el filtro.
- **¿Por qué el suavizado es más preciso que el filtrado en el medio de la serie y no en el último día?**
  Respuesta: Porque usa también los datos posteriores, y en el último día no hay datos posteriores.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es el filtro de Kalman *unscented* y en qué se diferencia del extendido para modelos no lineales?
   Pista: busca «unscented Kalman filter sigma points Julier Uhlmann».
2. ¿Qué es un filtro de partículas y cuándo conviene en lugar del de Kalman?
   Pista: busca «particle filter sequential Monte Carlo state space».
3. ¿Qué es la inicialización difusa exacta de Durbin y Koopman y por qué statsmodels descarta el primer término de la verosimilitud con la aproximada?
   Pista: busca «exact diffuse initialization Kalman filter Durbin Koopman».
4. ¿Qué es la crítica de Lucas y por qué motivó los modelos de equilibrio general con parámetros estructurales?
   Pista: busca «Lucas critique econometric policy evaluation».
5. ¿Qué es la ecuación algebraica de Riccati discreta y cómo se resuelve cuando el estado tiene varias dimensiones?
   Pista: busca «discrete algebraic Riccati equation Kalman steady state».

## Para saber más

### Para saber más

- [Kalman filter](https://en.wikipedia.org/wiki/Kalman_filter) · el filtro, sus variantes y su historia, en inglés
- [Bayesian Filtering and Smoothing (Särkkä)](https://users.aalto.fi/~ssarkka/pub/cup_book_online_20131111.pdf) · libro con el filtro y el suavizado como Bayes recursivo, versión en línea del autor, en inglés
- [UnobservedComponents en statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.tsa.statespace.structural.UnobservedComponents.html) · el nivel local y otros modelos estructurales en Python, en inglés
- [Dynare](https://www.dynare.org/) · el programa para resolver y estimar modelos DSGE, en inglés
- [Vector autoregression](https://en.wikipedia.org/wiki/Vector_autoregression) · el VAR y su versión bayesiana, en inglés
- [Dynamic stochastic general equilibrium](https://en.wikipedia.org/wiki/Dynamic_stochastic_general_equilibrium) · los modelos de equilibrio general, en inglés

---

# Redes bayesianas: modelo probabilístico y aprendizaje

*Una celda hinchada: ¿fue un defecto de fabricación o trabajó con calor? Una red bayesiana de cinco nodos responde con diez números en lugar de 31: Calor y Defecto causan Degradación, y la degradación da Hinchazón y Autonomía baja. Saber que la celda se degradó sube la probabilidad de defecto de 0,05 a 0,3137; saber además que hubo calor la baja a 0,1364, porque el calor ya explica la degradación. Este capítulo factoriza la conjunta con el grafo, lee las independencias con la d-separación, calcula con eliminación de variables, aprende las tablas con previas de Dirichlet y la estructura con un puntaje bayesiano, y separa lo que el grafo permite decir sobre causas de lo que no.*

> Versión en Markdown de la página, para leerla con un asistente de IA. Los laboratorios y diagramas interactivos están en https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html.

El material de Matemática está en proceso de curado: puede tener errores.

El [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html) terminó con una cadena de estados en la que cada uno dependía solo del anterior: un grafo muy simple que hacía posible el cálculo recursivo. Este capítulo toma esa idea en general. Muchas variables, cada una con unos pocos «padres», y un grafo dirigido que dice quién depende de quién. El grafo convierte una distribución conjunta enorme en un producto de tablas pequeñas, y la regla de Bayes, aplicada sobre esas tablas, propaga lo que se observa por toda la red. Las redes bayesianas como forma de representar el conocimiento en la inteligencia artificial clásica están en el [cap. 11 de Inteligencia artificial](https://aaramirez.github.io/inteligencia-artificial/11-redes-bayesianas.html); aquí se ven como modelo estadístico y se aprenden de los datos.

## Factorizar una conjunta con un grafo dirigido acíclico

> **Imagínalo así.** Un mecánico no memoriza la probabilidad de cada combinación de síntomas y causas de un motor: serían millones. Sabe cosas locales. Que una bujía gastada hace que el motor falle al arrancar; que el motor que falla gasta más combustible; que el frío empeora las bujías. Cada pieza de conocimiento une un efecto con sus causas directas. Con esas piezas, y la regla de Bayes, razona hacia atrás desde un síntoma hasta la causa más probable. Una red bayesiana es ese conocimiento local, escrito como un grafo y unas tablas.

**Observación 13.1** (La fábrica). **La fábrica** es Celdas Ejemplo, la fábrica ficticia de celdas de ion de litio del curso (datos ficticios, de `celdas.py`; las tablas están en `celdas.RED`). Su laboratorio de fallas usa una **red de diagnóstico** con cinco variables sí/no. **Calor**: la celda trabajó a alta temperatura ($P=0{,}20$). **Defecto**: tiene un defecto de fabricación ($0{,}05$). Las dos causan **Degradación**, con probabilidad 0,02 sin ninguna, 0,60 con solo el defecto, 0,30 con solo el calor y 0,90 con las dos. La degradación causa **Autonomía baja** (0,80 si hay degradación, 0,10 si no) e **Hinchazón** (0,40 y 0,01).

**Definición 13.2** (red bayesiana). Un **grafo dirigido acíclico** (*directed acyclic graph*, DAG) es un conjunto de nodos unidos por flechas sin ciclos dirigidos. Los **padres** (*parents*) de un nodo $X_i$, $\mathrm{pa}(X_i)$, son los nodos con una flecha hacia él; sus **descendientes**, los que se alcanzan siguiendo flechas desde él. Una **red bayesiana** (*Bayesian network*) es un DAG con nodos $X_1,\dots,X_n$ y, para cada nodo, una **tabla de probabilidad condicional** (*conditional probability table*, CPT) $P(X_i\mid\mathrm{pa}(X_i))$. La red define la distribución conjunta

$$
P(x_1,\dots,x_n)=\prod_{i=1}^nP\bigl(x_i\mid\mathrm{pa}(x_i)\bigr).\tag{13.1}
$$

Para la celda, con las iniciales C, D, G (de *deGradación*), A y H,

$$
P(c,d,g,a,h)=P(c)\,P(d)\,P(g\mid c,d)\,P(a\mid g)\,P(h\mid g).
$$

**Un ejemplo y un contraejemplo.** La cadena de estados del [cap. 12](https://aaramirez.github.io/mate-estadistica-bayesiana/12-filtro-de-kalman.html) es una red bayesiana con nodos $\mu_0,\mu_1,\dots$ y $y_1,y_2,\dots$ (con densidades normales en lugar de tablas). En cambio, un grafo con un ciclo $A\to B\to A$ no es un DAG: [(13.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-fact) pediría $P(a\mid b)P(b\mid a)$, y ese producto en general no suma 1 ni tiene esas condicionales. La aciclicidad es la que hace funcionar la siguiente proposición.

**Proposición 13.3** (la factorización es una distribución y sus tablas son sus condicionales). Para cualquier DAG y cualesquiera tablas, el producto [(13.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-fact) es una distribución de probabilidad, y bajo ella $P(X_i=x_i\mid\mathrm{pa}(X_i))$ es la tabla del nodo $i$.

**Demostración · [Proposición 13.3](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-valida).** Todo DAG admite un **orden topológico**: una numeración en la que cada padre va antes que sus hijos (se quita un nodo sin padres, se le da el número 1 y se repite; siempre existe uno, porque si cada nodo tuviera un padre, recorriendo padres hacia atrás se cerraría un ciclo). Numera así los nodos. Sea $p_k(x_1,\dots,x_k)=\prod_{i\le k}P(x_i\mid\mathrm{pa}(x_i))$; tiene sentido porque los padres de $x_i$ están entre $x_1,\dots,x_{i-1}$. Como $x_k$ solo aparece en su propia tabla, $\sum_{x_k}p_k=p_{k-1}\sum_{x_k}P(x_k\mid\mathrm{pa}(x_k))=p_{k-1}$. Por inducción hacia atrás, $p_k$ es la marginal de $(X_1,\dots,X_k)$ bajo $p_n$, y $\sum p_n=\sum_{x_1}P(x_1)=1$; como todos los factores son no negativos, $p_n$ es una distribución. Además, $P(x_k\mid x_1,\dots,x_{k-1})=p_k/p_{k-1}=P(x_k\mid\mathrm{pa}(x_k))$, que solo depende de los padres; promediando sobre los demás predecesores, $P(x_k\mid\mathrm{pa}(x_k))$ es la tabla. $\blacksquare$

∎

La demostración dice algo más: cada nodo, dados sus padres, es independiente de los nodos anteriores en el orden. Esa es la **propiedad de Markov local** (*local Markov property*): cada nodo es independiente de sus no descendientes dados sus padres. La sección siguiente la generaliza.

**Ejemplo 13.4** (la probabilidad de degradación). Sumando la conjunta sobre las demás variables, y usando que $\sum_aP(a\mid g)=\sum_hP(h\mid g)=1$:

$$
\begin{aligned}
P(G=\text{sí})&=\sum_{c,d}P(c)P(d)P(G=\text{sí}\mid c,d)\\
&=0{,}8\cdot0{,}95\cdot0{,}02+0{,}8\cdot0{,}05\cdot0{,}60+0{,}2\cdot0{,}95\cdot0{,}30+0{,}2\cdot0{,}05\cdot0{,}90,
\end{aligned}
$$

que da $0{,}0152+0{,}024+0{,}057+0{,}009=0{,}1052$. Del mismo modo, $P(\text{Autonomía baja})=0{,}1052\cdot0{,}8+0{,}8948\cdot0{,}1=0{,}1736$.

*Diagrama: **La red de diagnóstico de la celda.** Calor y Defecto arriba, sin padres, con sus probabilidades. Las dos apuntan a Degradación, cuya tabla tiene una fila por cada combinación de padres. Degradación apunta a Autonomía baja y a Hinchazón, cada una con su tabla de dos filas. Debajo, la factorización que el grafo dice.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-1))

¿Cuánto se ahorra? Una conjunta de cinco variables sí/no tiene $2^5=32$ casillas que suman 1: 31 números libres. La red necesita una probabilidad por fila de cada tabla: $1+1+4+2+2=10$. Con veinte variables sí/no la diferencia es brutal: $2^{20}-1=1\,048\,575$ números contra, si cada nodo tiene a lo sumo dos padres, $20\cdot2^2=80$. Menos números quiere decir menos datos para aprenderlos y menos opiniones de expertos para fijarlos.

*Diagrama: **Cuántos números hacen falta.** Izquierda, la celda: 31 para la conjunta, 10 para la red. Derecha, veinte variables con a lo sumo dos padres: más de un millón para la conjunta (en escala logarítmica) y a lo sumo 80 para la red.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-2))

> **Laboratorio interactivo: Red de diagnóstico: fija la evidencia en un nodo y mira propagarse las probabilidades por la red**
>
> Fija cualquier nodo en «sí» o «no» con sus botones (o vuelve a «?»). Cada nodo muestra su probabilidad de «sí» dada la evidencia, con una barra, y debajo, en el color de la previa, la que tenía sin evidencia. La lectura da todas las probabilidades y la de la evidencia, $P(e)$. Empieza por Hinchazón = sí y compara con la [proposición de explicar por la otra causa](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-explicar): ¿qué nodos se mueven y cuáles no cuando, además, fijas Degradación?
>
> Observa Hinchazón = sí: la probabilidad sube por la flecha hacia Degradación y de ahí a las dos causas, y baja de nuevo hacia Autonomía baja. Después marca Calor = sí y mira bajar el Defecto: es explicar por la otra causa.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-lab-1

## Independencia condicional y d-separación

El grafo no solo ahorra números: también dice, sin mirar las tablas, qué variables son independientes de cuáles. Todo sale de tres conexiones de tres nodos.

**Proposición 13.5** (las tres conexiones). Sean $A$, $M$ y $B$ con la distribución que factoriza según cada grafo.

1. **Cadena** (*chain*) $A\to M\to B$: $A\perp\!\!\!\perp B\mid M$.
2. **Bifurcación** (*fork*) $A\leftarrow M\to B$: $A\perp\!\!\!\perp B\mid M$.
3. **Colisionador** (*collider*) $A\to M\leftarrow B$: $A\perp\!\!\!\perp B$ sin condicionar, pero en general $A$ y $B$ **no** son independientes dado $M$.

**Demostración · [Proposición 13.5](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-tres).** **Cadena.** $P(a,m,b)=P(a)P(m\mid a)P(b\mid m)$. Dividiendo entre $P(m)$ y usando $P(a)P(m\mid a)/P(m)=P(a\mid m)$, queda $P(a,b\mid m)=P(a\mid m)\,P(b\mid m)$. **Bifurcación.** $P(a,m,b)=P(m)P(a\mid m)P(b\mid m)$, y al dividir entre $P(m)$, $P(a,b\mid m)=P(a\mid m)P(b\mid m)$. **Colisionador.** $P(a,b)=\sum_mP(a)P(b)P(m\mid a,b)=P(a)P(b)\sum_mP(m\mid a,b)=P(a)P(b)$. Dado $M$, $P(a,b\mid m)\propto P(a)P(b)P(m\mid a,b)$, que se factoriza en una función de $a$ por una de $b$ solo si $P(m\mid a,b)$ lo hace. En la celda no: $P(\text{Defecto}\mid\text{Degradación})=0{,}3137$ pero $P(\text{Defecto}\mid\text{Degradación},\text{Calor})=0{,}1364$; si Defecto y Calor fueran independientes dada la degradación, los dos números serían iguales. $\blacksquare$

∎

En la cadena y en la bifurcación, observar el nodo del medio **corta** el paso de información: si ya se sabe que la celda se degradó, saber que trabajó con calor no cambia la probabilidad de que tenga autonomía baja. En el colisionador pasa lo contrario: las dos causas son independientes hasta que se observa su efecto común (o un descendiente de él), y entonces **se conectan**.

*Diagrama: **Las tres conexiones.** Arriba, sin condicionar; abajo, con el nodo del medio observado (sombreado). En la cadena y en la bifurcación la información pasa sin condicionar y se bloquea al observar el medio. En el colisionador es al revés: bloqueado sin condicionar, abierto al observar el medio o un descendiente suyo.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-3))

**Definición 13.6** (d-separación). Un camino entre $X$ e $Y$ (una sucesión de nodos unidos por flechas, sin importar su sentido) está **bloqueado** por un conjunto $Z$ si tiene un nodo intermedio $M$ tal que: o bien $M$ es un colisionador del camino ($\to M\leftarrow$) y ni $M$ ni ninguno de sus descendientes está en $Z$; o bien $M$ no es colisionador y $M\in Z$. $X$ e $Y$ están **d-separados** (*d-separated*) por $Z$ si todos los caminos entre ellos están bloqueados.

**Teorema 13.7** (la d-separación es correcta y completa). (Verma y Pearl, 1988; Geiger, Verma y Pearl, 1990.) Si $X$ e $Y$ están d-separados por $Z$ en el DAG $\mathcal G$, entonces $X\perp\!\!\!\perp Y\mid Z$ en **toda** distribución que factorice según $\mathcal G$. Recíprocamente, si no están d-separados, existe una distribución que factoriza según $\mathcal G$ en la que $X$ e $Y$ no son independientes dado $Z$; Meek (1995) mostró que eso pasa para casi todas las tablas.

La idea de la primera parte es que el bloqueo de cada camino es, nodo por nodo, una de las tres conexiones de la [Proposición 13.5](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-tres), y que en un DAG la conjunta, condicionada en $Z$ y sumada sobre lo que no interesa, se parte en un factor que toca a $X$ y otro que toca a $Y$. La segunda parte es más delicada y se enuncia sin demostración. En la celda: Calor y Defecto están d-separados por el conjunto vacío (el único camino pasa por el colisionador Degradación), pero no por {Hinchazón}, que es descendiente del colisionador. Autonomía baja e Hinchazón no están d-separadas sin condicionar ($P(\text{Hinchazón}\mid\text{Autonomía baja})=0{,}199$ contra $P(\text{Hinchazón})=0{,}051$), pero sí dada la degradación. La propiedad de Markov local es un caso particular: los padres de un nodo bloquean todo camino hacia sus no descendientes.

*Diagrama: **Cómo decidir la d-separación.** Para cada camino entre $X$ e $Y$ y cada nodo intermedio $M$: si $M$ es colisionador, bloquea salvo que él o un descendiente esté en $Z$; si no lo es, bloquea si está en $Z$. Un camino con un nodo que bloquea está bloqueado; si todos lo están, $X\perp\!\!\!\perp Y\mid Z$.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-4))

> **Laboratorio interactivo: d-separación: elige dos nodos y un conjunto condicionante y comprueba si quedan independientes**
>
> Elige $X$ e $Y$ en las listas y pulsa los nodos que forman $Z$. La gráfica marca $X$, $Y$ y $Z$ y dibuja cada camino abierto o bloqueado; la lectura da el veredicto del grafo, el nodo que bloquea cada camino y, calculado con las tablas, el máximo de $|P(X\mid Y,Z)-P(X\mid Z)|$. Antes de mirar, predice con las tres reglas. Los atajos cargan los tres casos del texto.
>
> Primero predice con las tres reglas (cadena, bifurcación, colisionador) y luego mira la lectura: además del veredicto del grafo, el laboratorio calcula con las tablas de la red la mayor diferencia entre P(X | Y, Z) y P(X | Z). Si el grafo dice «d-separados», esa diferencia es exactamente cero.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-lab-2

### Explicar por la otra causa

El colisionador tiene una consecuencia práctica que confunde a la intuición: confirmar una causa **baja** la probabilidad de la otra. Se llama **explicar por la otra causa** (*explaining away*).

**Proposición 13.8** (explicar por la otra causa en la celda). En la red de la celda, $P(\text{Defecto})=0{,}05$, $P(\text{Defecto}\mid\text{Degradación})=0{,}3137$ y $P(\text{Defecto}\mid\text{Degradación},\text{Calor})=0{,}1364$.

**Demostración · [Proposición 13.8](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-explicar).** Como Calor y Defecto son independientes, $P(G=\text{sí}\mid D=\text{sí})=0{,}8\cdot0{,}60+0{,}2\cdot0{,}90=0{,}66$ y $P(G=\text{sí}\mid D=\text{no})=0{,}8\cdot0{,}02+0{,}2\cdot0{,}30=0{,}076$. Por Bayes,

$$
P(D\mid G)=\frac{0{,}05\cdot0{,}66}{0{,}05\cdot0{,}66+0{,}95\cdot0{,}076}=\frac{0{,}033}{0{,}1052}=0{,}3137.
$$

Con el calor observado, la verosimilitud de la degradación es la fila de la tabla con calor: $0{,}90$ con defecto y $0{,}30$ sin él, y la previa del defecto sigue siendo $0{,}05$, porque el calor no dice nada del defecto. Entonces $P(D\mid G,C)=0{,}05\cdot0{,}9/(0{,}05\cdot0{,}9+0{,}95\cdot0{,}3)=0{,}045/0{,}33=0{,}1364$. $\blacksquare$

∎

Si en cambio se sabe que **no** hubo calor, la probabilidad de defecto sube a 0,6122: alguien tiene que explicar la degradación. La misma lógica vale con un descendiente del colisionador: $P(\text{Defecto}\mid\text{Hinchazón})=0{,}2620$, que baja a 0,1301 si además hubo calor; con hinchazón y autonomía baja, $P(\text{Defecto})=0{,}3061$, y $P(\text{Calor}\mid\text{Hinchazón})=0{,}5436$.

*Diagrama: **Explicar por la otra causa.** La probabilidad de defecto: 0,05 sin evidencia; 0,3137 al saber que la celda se degradó; 0,1364 si además trabajó con calor, y 0,6122 si se sabe que no hubo calor. La flecha marca la caída: el calor «explica» la degradación y le quita trabajo al defecto.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-6))

> **Laboratorio interactivo: Explicar por la otra causa: observa el efecto común de dos causas y mira cómo confirmar una baja la probabilidad de la otra**
>
> Elige qué efecto se observa (Degradación, o uno de sus síntomas) y qué se sabe del calor. Las barras dan la probabilidad de defecto en las cuatro situaciones, con la elegida resaltada; la lectura da también cuánto sube la probabilidad de calor al ver el efecto. Mueve el deslizador, que cambia cuánto degrada el calor por sí solo: ¿cuándo desaparece el efecto de explicar por la otra causa?
>
> Calor y Defecto son independientes: saber del calor no cambia el 5 % de defecto. Pero una vez que se ve el efecto común, compiten por explicarlo. Mueve el deslizador hacia 0,02 (el calor casi no degrada) y mira cómo el efecto desaparece: si el calor no explica nada, saberlo no le quita nada al defecto.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-lab-5

## Inferencia exacta: eliminación de variables

Preguntar a la red es calcular $P(\text{consulta}\mid\text{evidencia})$. Con cinco nodos se puede sumar la conjunta en sus 32 casillas, como hace el laboratorio 13.1; con cien nodos serían $2^{100}$. La **eliminación de variables** (*variable elimination*) evita formar la conjunta usando que la suma se mete dentro del producto.

**Definición 13.9** (factor y eliminación de variables). Un **factor** $\phi(X_S)$ es una función no negativa de un subconjunto de variables. Para calcular $P(Q\mid e)$, se toman los factores de la red (las tablas, con la evidencia fijada); para cada variable $X$ que no es la consulta ni evidencia, en un orden elegido, se **multiplican** los factores que contienen a $X$ y se **suma** $X$ fuera del producto, lo que deja un factor nuevo sin $X$. Al final se multiplican los factores que quedan, que solo dependen de $Q$, y se normaliza.

**Proposición 13.10** (la eliminación de variables es exacta). Con cualquier orden, la eliminación de variables da $P(Q\mid e)$.

**Demostración · [Proposición 13.10](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-ve).** $P(Q,e)=\sum_{x}\prod_j\phi_j$, sumando sobre las variables por eliminar. Si $X$ es la primera, separa los factores en los que contienen a $X$ y los que no: $\sum_x\prod_j\phi_j=\prod_{j:X\notin\phi_j}\phi_j\cdot\sum_x\prod_{j:X\in\phi_j}\phi_j$, por la ley distributiva (los factores que no dependen de $x$ salen de la suma). La suma interior es el factor nuevo. La expresión que queda tiene la misma forma, con una variable menos; por inducción, al final se obtiene $P(Q,e)$ como producto de factores en $Q$, y normalizar sobre $Q$ divide entre $P(e)$. $\blacksquare$

∎

**Ejemplo 13.11** (P(Defecto | Hinchazón), paso a paso). Fija $H=\text{sí}$, que convierte $P(h\mid g)$ en el factor $\phi(G)=(0{,}01;\,0{,}40)$. Orden: A, C, G.

1. **A.** $\sum_aP(a\mid g)=1$: el factor desaparece. Un nodo sin evidencia ni descendientes observados no aporta nada.
2. **C.** $\tau_1(g,d)=\sum_cP(c)P(g\mid c,d)$; con $g=\text{sí}$ da 0,076 sin defecto y 0,66 con defecto (las cuentas de la proposición anterior).
3. **G.** $\tau_2(d)=\sum_g\tau_1(g,d)\,\phi(g)$: sin defecto, $0{,}076\cdot0{,}40+0{,}924\cdot0{,}01=0{,}0396$; con defecto, $0{,}66\cdot0{,}40+0{,}34\cdot0{,}01=0{,}2674$.
4. Multiplicar por $P(d)$ y normalizar: $0{,}05\cdot0{,}2674/(0{,}05\cdot0{,}2674+0{,}95\cdot0{,}0396)=0{,}01337/0{,}05103=0{,}2620$. De paso, el denominador es $P(\text{Hinchazón})=0{,}0510$.

El resultado no depende del orden, pero el trabajo sí. Con el orden de arriba, el factor más grande que se crea tiene 4 entradas; si se empieza por Degradación, hay que multiplicar sus tres tablas y queda un factor en (Calor, Defecto, Autonomía) con 8 entradas, 16 si Hinchazón no estuviera observada. El costo crece como $2^w$, donde $w$ es el tamaño del factor más grande, y el mejor orden posible da el **ancho de árbol** (*treewidth*) del grafo. Encontrar ese orden es difícil, y Cooper (1990) mostró que la inferencia exacta en una red bayesiana cualquiera es tan difícil como los problemas combinatorios más duros que se conocen: no se espera un algoritmo eficiente para toda red. En la práctica se usan heurísticas de orden (eliminar primero la variable que crea el factor más chico), el **árbol de uniones** (*junction tree*), que reutiliza los cálculos para todas las consultas, y, en redes grandes, aproximaciones por muestreo como las del [cap. 7](https://aaramirez.github.io/mate-estadistica-bayesiana/07-computacion-bayesiana.html).

*Diagrama: **Eliminación de variables con dos órdenes.** Izquierda, el buen orden para $P(\text{Defecto}\mid\text{Hinchazón})$: A desaparece, C deja $\tau_1(G,D)$, G deja $\tau_2(D)=(0{,}0396;\,0{,}2674)$, y el resultado es 0,2620. Derecha, empezar por Degradación crea un factor de tres variables. Abajo, el factor nuevo más grande en cada caso: 4 contra 8 entradas.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-5))

> **Laboratorio interactivo: Eliminación de variables animada: elige el orden de eliminación y mira el tamaño de los factores intermedios crecer o mantenerse**
>
> Elige la consulta y la evidencia; después elimina las variables que sobran en el orden que quieras, con sus botones, o usa uno de los dos órdenes de ejemplo. Cada paso escribe qué factores multiplica, de cuántas entradas es el producto y qué factor nuevo deja; las barras muestran el tamaño de cada producto. Al final, la lectura compara el resultado con la suma de las 32 casillas. Busca el orden con el producto más chico para la consulta Calor sin evidencia: ¿por qué es tan fácil?
>
> Elimina las variables que sobran, una por una, en el orden que quieras:
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-lab-3

## Aprender los parámetros con previas de Dirichlet

Hasta aquí las tablas venían dadas. En la práctica salen de datos: registros de celdas con sus cinco variables. Cada fila de cada tabla es una distribución categórica, y su previa conjugada es la Dirichlet, la generalización de la beta del [cap. 2](https://aaramirez.github.io/mate-estadistica-bayesiana/02-familias-conjugadas.html) a más de dos categorías.

**Definición 13.12** (distribución de Dirichlet). Para $\theta=(\theta_1,\dots,\theta_K)$ con $\theta_k\ge0$ y $\sum\theta_k=1$, la **Dirichlet** con parámetros $\alpha_k>0$ tiene densidad

$$
\text{Dir}(\theta\mid\alpha)=\frac{\Gamma(\alpha_0)}{\prod_k\Gamma(\alpha_k)}\prod_{k=1}^K\theta_k^{\alpha_k-1},\qquad \alpha_0=\sum_k\alpha_k,\tag{13.2}
$$

con media $E\theta_k=\alpha_k/\alpha_0$. Con $K=2$ es la $\text{Beta}(\alpha_1,\alpha_2)$.

**Teorema 13.13** (posterior Dirichlet-multinomial de una tabla). Sea $\theta_{ij}=(\theta_{ij1},\dots,\theta_{ijK})$ la fila $j$ (una combinación de padres) de la tabla del nodo $i$, y $N_{ijk}$ el número de casos con el nodo $i$ en el valor $k$ y sus padres en la combinación $j$. Si los datos son completos e independientes dados los parámetros y la previa es un producto de Dirichlet independientes, $\theta_{ij}\sim\text{Dir}(\alpha_{ij})$, entonces la posterior es otro producto de Dirichlet independientes,

$$
\theta_{ij}\mid\text{datos}\sim\text{Dir}(\alpha_{ij1}+N_{ij1},\dots,\alpha_{ijK}+N_{ijK}),\tag{13.3}
$$

y la verosimilitud marginal de los datos es

$$
m(\text{datos})=\prod_{i}\prod_{j}\frac{\Gamma(\alpha_{ij0})}{\Gamma(\alpha_{ij0}+N_{ij0})}\prod_k\frac{\Gamma(\alpha_{ijk}+N_{ijk})}{\Gamma(\alpha_{ijk})},\tag{13.4}
$$

con $\alpha_{ij0}=\sum_k\alpha_{ijk}$ y $N_{ij0}=\sum_kN_{ijk}$.

**Demostración · [Teorema 13.13](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-dirmult).** **Verosimilitud.** Por [(13.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-fact), la probabilidad de un caso es el producto, sobre los nodos, de la entrada de la tabla que corresponde a su valor y al de sus padres: $\prod_i\theta_{i,j(i),k(i)}$. Para los casos independientes, se multiplican, y agrupando entradas iguales, $L(\theta)=\prod_i\prod_j\prod_k\theta_{ijk}^{N_{ijk}}$: la verosimilitud se parte en un factor por cada fila. **Posterior.** Multiplicando por la previa, cada fila queda con $\prod_k\theta_{ijk}^{\alpha_{ijk}+N_{ijk}-1}$, el núcleo de [(13.3)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-post), y el producto sobre filas dice que siguen independientes. **Marginal.** Para cada fila, $\int\prod_k\theta_k^{N_k}\,\text{Dir}(\theta\mid\alpha)\,d\theta=\frac{\Gamma(\alpha_0)}{\prod\Gamma(\alpha_k)}\int\prod_k\theta_k^{\alpha_k+N_k-1}d\theta=\frac{\Gamma(\alpha_0)}{\prod\Gamma(\alpha_k)}\cdot\frac{\prod\Gamma(\alpha_k+N_k)}{\Gamma(\alpha_0+N_0)}$, porque la integral es el inverso de la constante de la $\text{Dir}(\alpha+N)$. Como la previa y la verosimilitud se parten por filas, la integral de su producto es el producto de las integrales. $\blacksquare$

∎

La media posterior de cada entrada es $(\alpha_{ijk}+N_{ijk})/(\alpha_{ij0}+N_{ij0})$: los conteos de los datos se mezclan con los **pseudoconteos** de la previa, como en la beta-binomial. Una elección estándar es la previa **BDeu** (*Bayesian Dirichlet equivalent uniform*): un único **tamaño de muestra equivalente** (*equivalent sample size*) $\alpha$ repartido por igual, $\alpha_{ijk}=\alpha/(q_ir_i)$, con $q_i$ combinaciones de padres y $r_i$ valores del nodo.

**Ejemplo 13.14** (la fila rara de la tabla de degradación). Con la red se simularon 10 000 celdas (semilla 2026; es la práctica de la sección siguiente). Con $\alpha=10$, la tabla de Degradación tiene 4 filas y 2 valores: $\alpha_{ijk}=1{,}25$, una $\text{Beta}(1{,}25;\,1{,}25)$ casi plana por fila. La fila «calor y defecto» es rara: 1 % de las celdas. Entre las primeras 1000 celdas hay 10 con calor y defecto, 9 degradadas: la posterior es $\text{Beta}(10{,}25;\,2{,}25)$, con media 0,82, entre la proporción 0,9 y el 0,5 de la previa. Con las 10 000 hay 99 casos y 89 degradadas: media $90{,}25/101{,}5=0{,}8892$, junto al 0,90 verdadero. En cambio, la fila «sin calor ni defecto» tiene 7661 casos, 146 degradados, y su media posterior $147{,}25/7663{,}5=0{,}0192$ casi no siente la previa.

*Diagrama: **Una fila de la tabla, aprendida.** La previa $\text{Beta}(1{,}25;\,1{,}25)$ de la fila «calor y defecto»; la posterior con 10 casos (9 degradados), ancha, con media 0,82; y la posterior con 99 casos (89), angosta, con media 0,8892, junto al 0,90 verdadero en línea discontinua.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-7))

> **Laboratorio interactivo: Aprender una tabla con Dirichlet: agrega casos a una probabilidad condicional y mira los conteos mezclarse con los de la previa**
>
> Elige una fila de la tabla de Degradación y el tamaño de muestra equivalente. Agrega celdas a mano o simula celdas de toda la red (semilla 2026; «Otra semilla» cambia la tanda): solo las que caen en la fila cuentan para ella. La gráfica dibuja la previa, la posterior, la proporción observada y el valor verdadero; la lectura da los pseudoconteos, los conteos y el peso de la previa, $2\alpha_{ijk}/(2\alpha_{ijk}+N)$. Simula 100 celdas y compara la fila «sin calor ni defecto» con la fila «calor y defecto».
>
> La simulación genera celdas de toda la red, pero solo las que caen en la fila elegida cuentan para ella. Con Calor = sí y Defecto = sí (1 % de las celdas), 100 celdas casi no aportan casos y manda la previa; con Calor = no y Defecto = no hay datos de sobra. Sube el tamaño equivalente: la previa pesa más y tira la media hacia 0,5.
>
> Se usa en la página: https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-lab-4

## Aprender la estructura: puntajes bayesianos y búsqueda

Si tampoco se conoce el grafo, hay que elegirlo. El enfoque bayesiano lo trata como cualquier modelo del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html): cada DAG $\mathcal G$ es un modelo, su evidencia es [(13.4)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-marg) con los conteos que ese grafo define, y se busca el grafo con el **puntaje** (*score*) $\log m(\text{datos}\mid\mathcal G)+\log P(\mathcal G)$ más alto. Con la previa BDeu y una previa uniforme sobre grafos, el puntaje es el **BDeu** (Heckerman, Geiger y Chickering, 1995); con $\alpha_{ijk}=1$ en todas las casillas es el de K2 (Cooper y Herskovits, 1992). Como la evidencia, el puntaje premia el ajuste y castiga los parámetros de más; para muchos datos se parece al criterio de información bayesiano (*Bayesian information criterion*, BIC) del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html).

Hay una limitación de fondo. Dos grafos son **equivalentes en el sentido de Markov** (*Markov equivalent*) si dicen las mismas independencias, y eso pasa exactamente cuando tienen el mismo esqueleto (las mismas uniones, sin mirar el sentido) y los mismos colisionadores sin arco entre las dos causas (Verma y Pearl, 1990). La cadena $A\to M\to B$, la cadena al revés y la bifurcación son equivalentes; el colisionador no. Ningún dato observacional distingue grafos equivalentes, y el BDeu les da el mismo puntaje: por eso se llama *equivalent*. Lo que se aprende es una **clase de equivalencia**. En la celda hay suerte: el colisionador Calor → Degradación ← Defecto obliga el sentido de esas dos flechas, y entonces también el de Degradación → Autonomía y Degradación → Hinchazón (al revés crearían colisionadores nuevos). La clase tiene un solo grafo y la estructura completa, con sus flechas, se puede recuperar.

*Diagrama: **Equivalencia y cuántos datos hacen falta.** Arriba, tres grafos de tres nodos equivalentes y el colisionador, distinto. Abajo, los arcos de la red de la celda que recupera la búsqueda voraz de equivalencias con el puntaje BDeu según el número de celdas simuladas: con 100 y 200, uno bien y tres invertidos; con 500 y 700, los cuatro bien y uno de más; desde 1000, exactamente los cuatro.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-9))

La segunda dificultad es la búsqueda. El número de DAG crece más rápido que exponencialmente: 543 con 4 nodos, 29 281 con 5 y unos $4{,}2\cdot10^{18}$ con 10 (Robinson, 1977). Con 5 nodos se podría probar todos; en general se usa una **búsqueda local**: el **ascenso de colina** (*hill climbing*) parte de un grafo, prueba agregar, quitar o invertir un arco, se queda con el cambio que más sube el puntaje y repite, con una lista tabú para no volver atrás. Como todo método local, se puede atascar: en la celda, un ascenso de colina puede terminar en un triángulo con las flechas Degradación → Calor, Degradación → Defecto y Calor → Defecto, que explica las mismas dependencias con un arco de más; con 10 000 celdas su BDeu es $-13\,799{,}01$, peor que el $-13\,796{,}60$ de la red verdadera, pero ningún cambio de un solo arco lo mejora. La **búsqueda voraz de equivalencias** (*greedy equivalence search*, GES; Chickering, 2002) recorre clases de equivalencia en lugar de grafos, en una fase que agrega arcos y otra que los quita, y con el puntaje BDeu encuentra la clase correcta cuando los datos tienden a infinito. La otra gran familia, la de **restricciones** (*constraint-based*), como el algoritmo PC, hace pruebas de independencia condicional y arma el grafo con la d-separación.

*Diagrama: **Cómo se aprende una red.** Con la estructura conocida, solo los parámetros: conteos por fila más una previa de Dirichlet. Sin ella, primero la estructura: un puntaje bayesiano como BDeu y una búsqueda (ascenso de colina, GES o exhaustiva si hay pocos nodos), que entrega un grafo o una clase de equivalencia; después, sus tablas. Al final, validar con datos nuevos y con los expertos.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-8))

### Práctica (en la terminal): Aprender la red de la celda con pgmpy

Vas a simular celdas de la red de diagnóstico, aprender su estructura con el puntaje BDeu y la búsqueda GES, y anotar cuántos datos hacen falta para recuperar los arcos originales. Trabaja en la carpeta `estadistica-bayesiana` del [cap. 1](https://aaramirez.github.io/mate-estadistica-bayesiana/01-de-la-verosimilitud-a-la-posterior.html), con el entorno activado, e instala `pgmpy`:

```
# Windows
cd $HOME\estadistica-bayesiana
.venv\Scripts\activate
pip install pgmpy

# macOS y Linux
cd ~/estadistica-bayesiana
source .venv/bin/activate
pip install pgmpy
```

1. Guarda este programa como `aprender_red.py` en la carpeta.

```
"""La red de diagnóstico de la celda: simula datos de ella y aprende su estructura con BDeu.

Uso: python aprender_red.py   (en la carpeta estadistica-bayesiana, junto a celdas.py)
"""
import logging
import warnings

warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from pgmpy.base import DAG
from pgmpy.causal_discovery import GES
from pgmpy.estimators import BayesianEstimator
from pgmpy.inference import VariableElimination
from pgmpy.models import DiscreteBayesianNetwork
from pgmpy.structure_score import BDeu
from celdas import RED

logging.disable(logging.WARNING)
VERDAD = {("Calor", "Degradacion"), ("Defecto", "Degradacion"),
          ("Degradacion", "Autonomia_baja"), ("Degradacion", "Hinchazon")}

# 1. Simular la red de arriba abajo (muestreo hacia adelante), semilla 2026
rng = np.random.default_rng(2026)
N = 10_000
c = rng.random(N) < RED["Calor"]["si"]
d = rng.random(N) < RED["Defecto"]["si"]
p_g = np.array([RED["Degradacion"][("si" if ci else "no", "si" if di else "no")]
                for ci, di in zip(c, d)])
g = rng.random(N) < p_g
a = rng.random(N) < np.where(g, RED["Autonomia_baja"]["si"], RED["Autonomia_baja"]["no"])
h = rng.random(N) < np.where(g, RED["Hinchazon"]["si"], RED["Hinchazon"]["no"])
datos = pd.DataFrame({"Calor": c, "Defecto": d, "Degradacion": g,
                      "Autonomia_baja": a, "Hinchazon": h}).replace({True: "si", False: "no"})
print("Frecuencia de 'si':", (datos == "si").mean().round(4).to_dict())

def comparar(arcos):
    bien = len(arcos & VERDAD)
    invertidos = len({(v, u) for u, v in arcos} & VERDAD)
    return f"{bien} de 4 bien, {invertidos} invertidos, {len(arcos) - bien - invertidos} de más"

# 2. Aprender la estructura: puntaje BDeu y búsqueda GES, con más y más datos
for n in [100, 200, 500, 700, 1000, 2000, 5000, 10_000]:
    sub = datos.iloc[:n]
    ges = GES(scoring_method=BDeu(sub, equivalent_sample_size=10), return_type="dag").fit(sub)
    print(f"n = {n:>6}: {comparar(set(ges.causal_graph_.edges()))}  {sorted(ges.causal_graph_.edges())}")

# Una trampa de la búsqueda local: el triángulo que invierte la colisión y agrega Calor -> Defecto
puntaje = BDeu(datos, equivalent_sample_size=10)
trampa = DAG([("Degradacion", "Calor"), ("Degradacion", "Defecto"), ("Calor", "Defecto"),
              ("Degradacion", "Autonomia_baja"), ("Degradacion", "Hinchazon")])
print(f"BDeu de la red verdadera: {puntaje.score(DAG(sorted(VERDAD))):.2f}  "
      f"de la trampa: {puntaje.score(trampa):.2f}")

# 3. Con la estructura verdadera, las tablas con previas de Dirichlet (BDeu) y una consulta
red = DiscreteBayesianNetwork(sorted(VERDAD))
red.add_cpds(*BayesianEstimator(red, datos).get_parameters(prior_type="BDeu",
                                                         equivalent_sample_size=10))
tabla = red.get_cpds("Degradacion")
print("P(Degradación = sí | Calor, Defecto) aprendida:")
for ci in ["no", "si"]:
    for di in ["no", "si"]:
        p = tabla.get_value(Degradacion="si", Calor=ci, Defecto=di)
        print(f"  Calor={ci}, Defecto={di}: {p:.4f}   (verdad {RED['Degradacion'][(ci, di)]})")
inf = VariableElimination(red)
for ev in [{"Degradacion": "si"}, {"Degradacion": "si", "Calor": "si"}]:
    q = inf.query(["Defecto"], evidence=ev, show_progress=False)
    print("P(Defecto = sí |", ev, ") =", round(float(q.get_value(Defecto="si")), 4))
```

2. Ejecútalo (tarda unos segundos):

```
python aprender_red.py
```

**Qué observar:** con 100 y 200 celdas, GES acierta 1 arco e invierte 3, y agrega 2 de más: con tan pocas celdas degradadas (unas 10 de cada 100), los datos no alcanzan para ver el colisionador. Con 500 y 700 ya están los cuatro arcos bien orientados, con uno de más (Defecto → Hinchazón). **Desde 1000 celdas la estructura sale exacta**, con sus flechas, y se mantiene con 2000, 5000 y 10 000. La trampa del ascenso de colina tiene BDeu −13 799,01 contra −13 796,60 de la red verdadera. Las tablas aprendidas con las 10 000 celdas quedan cerca de las verdaderas (0,0192; 0,6097; 0,3105 y 0,8892 contra 0,02; 0,60; 0,30 y 0,90), y la eliminación de variables de pgmpy da $P(\text{Defecto}\mid\text{Degradación})=0{,}3187$ y, con calor, 0,1325, cerca de los 0,3137 y 0,1364 exactos. Otras semillas cambian el umbral: el número de celdas necesario depende sobre todo de cuántas caen en las filas raras de la tabla.

## Redes bayesianas y causalidad: lo que el grafo permite y lo que no

Las flechas de la red de la celda se dibujaron de causa a efecto, y es tentador leerlas así. Pero la factorización [(13.1)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-fact) solo habla de probabilidades: la cadena $A\to M\to B$ y la cadena al revés describen exactamente las mismas distribuciones. Para que el grafo diga algo de causas hace falta un supuesto más.

**Definición 13.15** (red causal e intervención). Una red bayesiana es **causal** si cada tabla $P(x_i\mid\mathrm{pa}(x_i))$ describe un mecanismo estable que sigue valiendo cuando se interviene en otras variables. Una **intervención** (*intervention*) $\mathrm{do}(X_j=x)$ fija $X_j$ desde afuera: se borra su tabla (se cortan las flechas que entran a $X_j$) y se deja el resto. La distribución intervenida es la **factorización truncada**

$$
P\bigl(x\mid\mathrm{do}(X_j=x_j^*)\bigr)=\prod_{i\ne j}P\bigl(x_i\mid\mathrm{pa}(x_i)\bigr)\quad\text{con }x_j=x_j^*.\tag{13.5}
$$

**Observar no es intervenir.** Si se *observa* que una celda se degradó, la probabilidad de que haya trabajado con calor sube de 0,20 a 0,6274: la degradación es evidencia del calor. Si en cambio se degrada la celda a propósito en un ensayo, $\mathrm{do}(\text{Degradación}=\text{sí})$, la flecha del calor a la degradación se corta y, por [(13.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-do), $P(\text{Calor}\mid\mathrm{do}(\cdot))=0{,}20$: degradar una celda no la hace haber trabajado con calor. Hacia abajo, en cambio, las dos coinciden: $P(\text{Hinchazón}\mid\text{Degradación})=P(\text{Hinchazón}\mid\mathrm{do}(\text{Degradación}))=0{,}40$, porque esa flecha sale de la variable intervenida.

*Diagrama: **Observar contra intervenir.** Izquierda: se observa la degradación y las flechas quedan; $P(\text{Calor})$ sube a 0,6274. Derecha: se interviene, se cortan las flechas que entran a Degradación y $P(\text{Calor})$ se queda en 0,20. Hinchazón da 0,40 en los dos lados.* ([ver el diagrama](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#13-diagrama-10))

**Lo que el grafo permite.** Con una red causal conocida, [(13.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-do) responde preguntas de intervención con datos observacionales: el cálculo *do* de Pearl dice cuándo y cómo, y el criterio de la puerta trasera (*back-door*) dice qué variables ajustar para estimar un efecto causal. **Lo que no permite.** Aprender la estructura de datos observacionales da, a lo sumo, una clase de equivalencia, y para leerla como causal hacen falta supuestos que los datos no prueban: que no haya causas comunes sin medir (*suficiencia causal*) y que las independencias de los datos sean solo las del grafo (*fidelidad*, *faithfulness*). Si un factor sin medir, como el proveedor del separador, influyera a la vez en el defecto y en la hinchazón, la red aprendida podría unir Defecto y Hinchazón con una flecha que no es causal. La herramienta que rompe esas dudas es el experimento aleatorizado, que es una intervención: asignar al azar quién trabaja con calor corta todas las flechas que entran a Calor ([Diseño de experimentos, cap. 1](https://aaramirez.github.io/mate-diseno-de-experimentos/01-metodo-experimental.html)).

> **En la práctica.** **Redes bayesianas en el diagnóstico.** Las redes bayesianas nacieron en la inteligencia artificial de los años ochenta (Pearl, 1988) y se usan donde hay que razonar con incertidumbre desde síntomas hasta causas: diagnóstico médico (la red ALARM (*A Logical Alarm Reduction Mechanism*), de 37 nodos, modela el monitoreo de un paciente en anestesia y es un banco de pruebas clásico para aprender estructuras), diagnóstico de fallas en equipos y redes de telecomunicaciones, confiabilidad y mantenimiento predictivo, análisis de riesgos. El clasificador **Bayes ingenuo** (*naive Bayes*) de los filtros de spam es la red más simple: la clase como único padre de todas las palabras ([Aprendizaje estadístico, cap. 3](https://aaramirez.github.io/aprendizaje-estadistico/03-clasificacion.html)). Los modelos ocultos de Markov y el filtro de Kalman son redes bayesianas dinámicas. En software, `pgmpy` en Python, `bnlearn` en R y programas comerciales como Hugin, Netica o GeNIe aprenden, consultan y dibujan redes; las bibliotecas de inferencia causal como DoWhy parten de un grafo causal.

## Ejercicios

**Ejercicio 13.1** ★☆☆. Con la factorización de la celda, calcula $P(\text{Hinchazón}=\text{sí})$ sabiendo que $P(\text{Degradación})=0{,}1052$.

**Pista.** Suma sobre la degradación: $P(H)=\sum_gP(g)P(H\mid g)$.

**Solución.** $0{,}1052\cdot0{,}40+0{,}8948\cdot0{,}01=0{,}04208+0{,}00895=0{,}0510$, el mismo denominador del ejemplo de eliminación de variables.

**Ejercicio 13.2** ★☆☆. Si se agregara una flecha de Calor a Autonomía baja (el calor también acorta la autonomía por sí solo), ¿cuántos números libres tendría la red? ¿Seguiría siendo un DAG?

**Pista.** La tabla de Autonomía baja pasaría a tener una fila por cada combinación de sus dos padres.

**Solución.** $1+1+4+4+2=12$. Sí: la nueva flecha no cierra ningún ciclo dirigido, porque de Autonomía baja no sale ninguna flecha.

**Ejercicio 13.3** ★★☆. Calcula $P(\text{Defecto}\mid\text{Degradación},\ \text{sin calor})$ y explica por qué es mayor que $P(\text{Defecto}\mid\text{Degradación})$.

**Pista.** Usa la fila «sin calor» de la tabla: 0,60 con defecto y 0,02 sin él.

**Solución.** $0{,}05\cdot0{,}60/(0{,}05\cdot0{,}60+0{,}95\cdot0{,}02)=0{,}030/0{,}049=0{,}6122$. Sin calor, la degradación necesita otra explicación y el defecto es casi la única: sube de 0,3137 a 0,6122. Es la otra cara de explicar por la otra causa.

**Ejercicio 13.4** ★★☆. En la red de la celda, ¿están d-separados Autonomía baja y Defecto por {Hinchazón}? ¿Y por {Degradación}? Justifica con la definición.

**Pista.** El único camino es Autonomía baja ← Degradación ← Defecto. ¿Qué tipo de nodo es Degradación en ese camino?

**Solución.** En ese camino Degradación no es colisionador (es una cadena). Por {Hinchazón}: Degradación no está en $Z$, así que el camino está abierto y no están d-separados (de hecho $P(\text{Defecto}\mid\text{Autonomía baja},\text{Hinchazón})=0{,}3061\ne0{,}2620=P(\text{Defecto}\mid\text{Hinchazón})$). Por {Degradación}: el nodo intermedio está en $Z$ y el camino queda bloqueado: están d-separados.

**Ejercicio 13.5** ★★☆. Con la previa BDeu de tamaño equivalente 10, calcula la media posterior de $P(\text{Degradación}\mid\text{sin calor ni defecto})$ con los 7661 casos de esa fila y 146 degradados, y compárala con la proporción observada. ¿Cuánto pesa la previa?

**Pista.** $\alpha_{ijk}=10/8=1{,}25$; el peso de la previa es $2{,}5/(2{,}5+7661)$.

**Solución.** $(146+1{,}25)/(7661+2{,}5)=147{,}25/7663{,}5=0{,}0192$; la proporción es $146/7661=0{,}01906$. El peso de la previa es $2{,}5/7663{,}5=0{,}0003$: con miles de casos la previa casi no cuenta. En la fila «calor y defecto», con 10 casos, pesaba $2{,}5/12{,}5=0{,}2$.

**Ejercicio 13.6** ★★★. Demuestra que, para una sola variable categórica con previa $\text{Dir}(\alpha)$, la probabilidad de una sucesión de $N$ observaciones con conteos $N_k$ es $\frac{\Gamma(\alpha_0)}{\Gamma(\alpha_0+N)}\prod_k\frac{\Gamma(\alpha_k+N_k)}{\Gamma(\alpha_k)}$ calculándola como producto de predictivas secuenciales, sin integrar.

**Pista.** La predictiva de la observación siguiente, después de haber visto $n_k$ de cada categoría, es $(\alpha_k+n_k)/(\alpha_0+n)$.

**Solución.** Por la regla de la cadena, la probabilidad de la sucesión es el producto de las predictivas. Cada vez que aparece la categoría $k$ por $(m+1)$-ésima vez, el numerador aporta $\alpha_k+m$, y los numeradores de la categoría $k$ dan $\alpha_k(\alpha_k+1)\cdots(\alpha_k+N_k-1)=\Gamma(\alpha_k+N_k)/\Gamma(\alpha_k)$. Los denominadores son $\alpha_0(\alpha_0+1)\cdots(\alpha_0+N-1)=\Gamma(\alpha_0+N)/\Gamma(\alpha_0)$, sin importar el orden. Es la misma identidad del [cap. 6](https://aaramirez.github.io/mate-estadistica-bayesiana/06-seleccion-de-modelos.html): la evidencia es el producto de las predictivas, y no depende del orden de los datos.

**Ejercicio 13.7** ★★★. Demuestra con [(13.5)](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#eq:bay13-do) que si $X_k$ no es descendiente de $X_j$, entonces $P(x_k\mid\mathrm{do}(X_j=x_j^*))=P(x_k)$. ¿Qué dice eso de $P(\text{Calor}\mid\mathrm{do}(\text{Degradación}))$?

**Pista.** En un orden topológico en el que $X_j$ quede después de todos sus no descendientes, suma primero las variables de $X_j$ en adelante.

**Solución.** Elige un orden topológico donde los no descendientes de $X_j$ vayan antes que $X_j$ y sus descendientes (existe: los descendientes de $X_j$ y $X_j$ mismo forman un conjunto cerrado hacia abajo). En la factorización truncada, sumando sobre los descendientes de $X_j$ de atrás hacia adelante, cada tabla suma 1, como en la [Proposición 13.3](https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html#bay13-valida); $X_j$ ya no tiene tabla. Queda el producto de las tablas de los no descendientes, que es su marginal sin intervención. Calor no desciende de Degradación, así que $P(\text{Calor}\mid\mathrm{do}(\text{Degradación}))=P(\text{Calor})=0{,}20$.

**Ejercicio 13.8** ★★★. Para dos variables sí/no, demuestra que los grafos $A\to B$ y $B\to A$ alcanzan la misma log-verosimilitud máxima con cualquier tabla de conteos $n_{ab}$. ¿Qué dice eso sobre aprender el sentido de una flecha con datos observacionales?

**Pista.** Con los estimadores de máxima verosimilitud, $\hat P(a)\hat P(b\mid a)=\hat P(a,b)$.

**Solución.** Para $A\to B$, los estimadores son $\hat P(a)=n_a/n$ y $\hat P(b\mid a)=n_{ab}/n_a$, y la log-verosimilitud máxima es $\sum_{ab}n_{ab}\log(\hat P(a)\hat P(b\mid a))=\sum_{ab}n_{ab}\log(n_{ab}/n)$. Para $B\to A$, $\hat P(b)\hat P(a\mid b)=(n_b/n)(n_{ab}/n_b)=n_{ab}/n$: el mismo número. Los dos grafos son equivalentes en el sentido de Markov (sin independencias, con el mismo esqueleto) y los datos observacionales no pueden distinguir el sentido; hace falta un colisionador, un supuesto o un experimento.

## Con la IA

### Prompt para la IA: Arma la red de mi problema

```
Te voy a describir un problema de diagnóstico con sus variables (causas posibles, síntomas, condiciones). Ayúdame a dibujar el grafo dirigido: qué flechas pondrías y por qué, qué independencias implica según la d-separación, cuántos números necesitan sus tablas y cuáles podría pedirle a un experto en lugar de estimarlos. Señala dónde hay colisionadores y qué efecto de explicar por la otra causa esperaría.
```

### Prompt para la IA: Revisa mi d-separación

```
Te voy a pasar un grafo, dos variables y un conjunto condicionante, con mi respuesta de si están d-separadas. Revisa camino por camino, dime en cuál me equivoqué y por qué, sin darme la respuesta final hasta que lo intente de nuevo.
```

## La idea clave

Una red bayesiana escribe una distribución conjunta como el producto de una tabla por nodo, cada una condicionada solo en los padres del nodo. Con eso se ahorran casi todos los números: 10 en lugar de 31 para la celda, 80 en lugar de un millón para veinte variables. El grafo dice además qué es independiente de qué: la cadena y la bifurcación se cierran al observar el nodo del medio y el colisionador se abre, y de ahí sale que confirmar una causa le quita probabilidad a la otra (0,3137 → 0,1364). La eliminación de variables responde preguntas sumando dentro del producto, con un costo que depende del orden. Las tablas se aprenden con previas de Dirichlet, que suman pseudoconteos a los conteos, y la estructura con la verosimilitud marginal del grafo como puntaje y una búsqueda; con 1000 celdas simuladas, GES recupera los cuatro arcos de la celda. Lo que el grafo dice sobre causas depende de supuestos que los datos solos no prueban. **Un grafo dirigido convierte una distribución enorme en un producto de distribuciones pequeñas y locales.**

## Pruébate

### Pruébate

- **¿Qué se multiplica en la factorización de una red bayesiana?**
  Respuesta: Una tabla por nodo: la probabilidad del nodo dados sus padres.
- **¿Por qué un ciclo dirigido no está permitido?**
  Respuesta: Porque sin un orden topológico el producto de condicionales en general no es una distribución ni tiene esas condicionales.
- **¿En cuál de las tres conexiones observar el nodo del medio conecta a los extremos?**
  Respuesta: En el colisionador $A\to M\leftarrow B$.
- **¿Qué es explicar por la otra causa?**
  Respuesta: Que, observado un efecto común, confirmar una de sus causas baja la probabilidad de la otra.
- **¿De qué depende el costo de la eliminación de variables?**
  Respuesta: Del tamaño del factor más grande que se crea, que depende del orden de eliminación.
- **¿Qué parte del grafo no se puede aprender con datos observacionales?**
  Respuesta: El sentido de las flechas dentro de una clase de equivalencia de Markov, es decir, lo que no fijan los colisionadores.

## Para investigar

### Para investigar

*Estas preguntas no se responden en el capítulo: búscalas por tu cuenta.*

1. ¿Qué es la manta de Markov (*Markov blanket*) de un nodo y por qué basta para predecirlo?
   Pista: busca «Markov blanket parents children spouses».
2. ¿Cómo funciona el algoritmo del árbol de uniones de Lauritzen y Spiegelhalter?
   Pista: busca «junction tree algorithm Lauritzen Spiegelhalter 1988».
3. ¿Qué es una compuerta *noisy-OR* y por qué reduce los parámetros de un nodo con muchos padres?
   Pista: busca «noisy-OR Bayesian network».
4. ¿Cómo aprende el algoritmo PC la estructura con pruebas de independencia, y qué hace FCI (*fast causal inference*) cuando puede haber variables ocultas?
   Pista: busca «PC algorithm FCI causal discovery latent confounders».
5. ¿Qué es el criterio de la puerta trasera y cómo dice qué variables ajustar para estimar un efecto causal?
   Pista: busca «back-door criterion Pearl adjustment».

## Para saber más

### Para saber más

- [Bayesian network](https://en.wikipedia.org/wiki/Bayesian_network) · las redes bayesianas, la d-separación y la inferencia, en inglés
- [A Tutorial on Learning With Bayesian Networks (Heckerman)](https://arxiv.org/abs/2002.00269) · el tutorial clásico sobre aprender parámetros y estructura con Dirichlet, en inglés
- [pgmpy](https://pgmpy.org/) · la biblioteca de Python para modelos gráficos probabilísticos, en inglés
- [bnlearn](https://www.bnlearn.com/) · el paquete de R para aprender redes bayesianas, con sus redes de ejemplo, en inglés
- [Causality (Pearl)](http://bayes.cs.ucla.edu/BOOK-2K/) · la página del libro de Pearl sobre causalidad, en inglés
- [Causal model](https://en.wikipedia.org/wiki/Causal_model) · modelos causales, intervenciones y el cálculo do, en inglés
