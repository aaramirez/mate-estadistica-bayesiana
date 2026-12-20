---
titulo: "Redes bayesianas: modelo probabilístico y aprendizaje"
curso: "Estadística bayesiana"
posicion: "Capítulo 13 de 13"
url: https://aaramirez.github.io/mate-estadistica-bayesiana/13-redes-bayesianas.html
autor: "Alexander A. Ramírez M."
licencia: "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/deed.es)"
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
