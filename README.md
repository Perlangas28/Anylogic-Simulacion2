
# SIMULACIÓN 2: Comparación de sistemas de colas M/M/2 y 2×M/M/1

**Profesor:** Ricardo Medel  
**Institución:** Instituto Politécnico Nacional  
**Autora:** Perla Blancas Hernández  

---

## 1. Introducción

La teoría de colas permite analizar sistemas de atención donde las llegadas de usuarios y los tiempos de servicio presentan variabilidad aleatoria. Mediante modelos estocásticos es posible calcular indicadores de desempeño como el número promedio de clientes en espera, los tiempos de atención y la probabilidad de tener que esperar.

El objetivo de este trabajo es comparar dos configuraciones de un sistema con dos servidores idénticos:

- **Configuración A:** Una fila compartida por dos servidores (M/M/2).
- **Configuración B:** Dos filas independientes con un servidor por fila (2×M/M/1).

Se realiza un análisis matemático en estado estacionario y posteriormente se validan los resultados mediante simulación de eventos discretos (DES) en AnyLogic, incluyendo una representación animada en 3D.

## 2. Planteamiento del problema

Se considera un sistema de atención con dos servidores idénticos, una tasa total de llegadas de clientes `λ` y una tasa de servicio individual `μ`.

Se comparan dos arquitecturas con la misma capacidad instalada y demanda total.

| Característica | Configuración A | Configuración B |
|---|---|---|
| Modelo | M/M/2 | 2×M/M/1 |
| Número de filas | 1 | 2 |
| Número de servidores | 2 compartidos | 1 por fila |
| Llegadas | Poisson (λ) | Poisson (λ/2) por fila |
| Servicio | Exponencial (μ) | Exponencial (μ) |
| Disciplina | FIFO | FIFO independiente |
| Cambio de fila | No aplica | No permitido |
| Capacidad global | 2μ | 2μ |

La condición de estabilidad para ambas configuraciones es:

\[
\rho=\frac{\lambda}{2\mu}<1
\]

Donde:

- `λ`: tasa total de llegadas.
- `μ`: tasa de servicio de cada servidor.
- `ρ`: factor de utilización individual de los servidores.

Las métricas que se desean comparar son:

- `PW`: Probabilidad de espera.
- `Lq`: Número promedio de clientes en fila.
- `L`: Número promedio de clientes en el sistema.
- `Wq`: Tiempo promedio de espera en fila.
- `W`: Tiempo promedio de estancia en el sistema.

---

## 3. Configuración A: Modelo M/M/2

### 3.1. Formulación matemática

El sistema se modela como un proceso de nacimiento y muerte, donde `N(t)` representa el número de clientes presentes en el sistema.

Las tasas de transición son:

**Tasa de llegadas:**

\[
\lambda_n=\lambda,\quad n\geq 0
\]

**Tasa de salidas:**

\[
\mu_n=
\begin{cases}
n\mu & n=1\\
2\mu & n\geq 2
\end{cases}
\]

La utilización del sistema se define como:

\[
\rho=\frac{\lambda}{2\mu}
\]

Para garantizar un estado estacionario se requiere:

\[
\rho<1
\]

### 3.2. Distribución estacionaria

Aplicando las ecuaciones de balance detallado:

\[
P_n=
\begin{cases}
P_0 & n=0\\
2\rho^nP_0 & n\geq 1
\end{cases}
\]

Mediante la condición de normalización se obtiene:

\[
P_0=\frac{1-\rho}{1+\rho}
\]

Por lo tanto, la distribución estacionaria queda definida por:

\[
P_n=2\rho^n\frac{1-\rho}{1+\rho},
\quad n\geq 1
\]

### 3.3. Indicadores de desempeño

**Probabilidad de espera (PW)**

Un cliente debe esperar cuando ambos servidores están ocupados.

\[
PW=\frac{2\rho^2}{1+\rho}
\]

**Número promedio de clientes en fila (Lq)**

\[
L_q=\frac{2\rho^3}{1-\rho^2}
\]

**Tiempo promedio de espera (Wq)**

Aplicando la Ley de Little:

\[
W_q=\frac{L_q}{\lambda}
\]

\[
W_q=\frac{\rho^2}{\mu(1-\rho^2)}
\]

**Tiempo promedio en el sistema (W)**

\[
W=W_q+\frac{1}{\mu}
\]

\[
W=\frac{1}{\mu(1-\rho^2)}
\]

**Número promedio de clientes en el sistema (L)**

\[
L=\lambda W
\]

\[
L=\frac{2\rho}{1-\rho^2}
\]

**Servidores ocupados en promedio:**

\[
L-L_q=2\rho
\]

### 3.4. Validación gráfica

El análisis gráfico contempla cuatro aspectos:

1. **Distribución estacionaria:** Representa las probabilidades de encontrar diferentes cantidades de clientes en el sistema. El estado `N=2` marca el inicio de la región donde existe espera.
2. **Número de clientes:** Compara `L`, `Lq` y los servidores ocupados, mostrando el crecimiento de la congestión cuando la utilización se aproxima a uno.
3. **Tiempos de espera:** Compara `W` y `Wq`, evidenciando el incremento del tiempo de espera conforme aumenta la demanda.
4. **Probabilidad de espera:** Contrasta la expresión analítica con los resultados obtenidos mediante simulación Monte Carlo.

### 3.5. Resultados de simulación

| Métrica | Analítico | Simulación DES | Error relativo |
|---|---:|---:|---:|
| PW | 0.6429 | 0.6425 | 0.06% |
| Lq | 1.9286 | 1.9004 | 1.46% |
| L | 3.4286 | 3.3987 | 0.87% |
| Wq | 0.2143 | 0.2108 | 1.65% |
| W | 0.3810 | 0.3769 | 1.06% |

---

## 4. Configuración B: Dos sistemas M/M/1 en paralelo

### 4.1. Formulación matemática

En esta configuración, el flujo total de llegadas se divide equitativamente entre dos filas independientes.

Por la propiedad de adelgazamiento de Poisson (*Poisson Thinning*), cada línea recibe una tasa de llegadas de:

\[
\lambda_i=\frac{\lambda}{2}
\]

Cada subsistema corresponde a un modelo M/M/1 independiente, con un servidor exclusivo.

La utilización individual es:

\[
\rho=\frac{\lambda/2}{\mu}
\]

\[
\rho=\frac{\lambda}{2\mu}
\]

La condición de estabilidad es:

\[
\rho<1
\]

### 4.2. Distribución estacionaria

Para cada línea, las probabilidades estacionarias se obtienen mediante las ecuaciones de balance detallado:

\[
P_n^{(i)}=\rho^nP_0^{(i)}
\]

Aplicando la condición de normalización:

\[
P_0^{(i)}=1-\rho
\]

Por lo tanto:

\[
P_n^{(i)}=(1-\rho)\rho^n
\]

La probabilidad de que ambos sistemas estén vacíos es:

\[
P(0,0)=(1-\rho)^2
\]

### 4.3. Indicadores de desempeño

**Probabilidad de espera (PW)**

Un cliente debe esperar cuando el servidor de la línea seleccionada se encuentra ocupado.

\[
PW=1-(1-\rho)
\]

\[
PW=\rho
\]

**Número promedio de clientes en fila (Lq)**

Para cada línea:

\[
L_{q,i}=\frac{\rho^2}{1-\rho}
\]

Para las dos líneas:

\[
L_q=\frac{2\rho^2}{1-\rho}
\]

**Tiempo promedio de espera (Wq)**

Aplicando la Ley de Little:

\[
W_q=\frac{L_q}{\lambda}
\]

\[
W_q=\frac{\rho}{\mu(1-\rho)}
\]

**Tiempo promedio en el sistema (W)**

\[
W=W_q+\frac{1}{\mu}
\]

\[
W=\frac{1}{\mu(1-\rho)}
\]

**Número promedio de clientes en el sistema (L)**

\[
L=\lambda W
\]

\[
L=\frac{2\rho}{1-\rho}
\]

**Servidores ocupados en promedio:**

\[
L-L_q=2\rho
\]

### 4.4. Validación gráfica

El análisis gráfico contempla cuatro aspectos:

1. **Umbral de espera:** En cada fila, basta con que exista un cliente en servicio para que el siguiente tenga que esperar.
2. **Número de clientes:** El crecimiento de `L` y `Lq` es más pronunciado que en el modelo M/M/2.
3. **Tiempos de espera:** La separación de las filas genera mayores tiempos de espera debido a la falta de intercambio de capacidad entre servidores.
4. **Probabilidad de espera:** La probabilidad aumenta linealmente con la utilización, siguiendo la expresión `PW = ρ`.

### 4.5. Resultados de simulación

| Métrica | Analítico | Simulación DES | Error relativo |
|---|---:|---:|---:|
| PW | 0.7500 | 0.7474 | 0.34% |
| Lq | 4.5000 | 4.4811 | 0.42% |
| L | 6.0000 | 5.9795 | 0.34% |
| Wq | 0.5000 | 0.4969 | 0.61% |
| W | 0.6667 | 0.6631 | 0.53% |

---

## 5. Comparación de resultados

Para realizar una comparación directa se utilizan los mismos parámetros de operación:

- Tasa de llegadas: `λ = 9 clientes/h`.
- Tasa de servicio por servidor: `μ = 6 clientes/h`.
- Número de servidores: `2`.
- Factor de utilización: `ρ = 0.75`.

### 5.1. Comparación analítica y simulada

| Métrica | A: M/M/2 Analítico | A: Simulación | B: 2×M/M/1 Analítico | B: Simulación |
|---|---:|---:|---:|---:|
| PW | 0.6429 | 0.6425 | 0.7500 | 0.7474 |
| Lq | 1.9286 | 1.9004 | 4.5000 | 4.4811 |
| L | 3.4286 | 3.3987 | 6.0000 | 5.9795 |
| Wq | 0.2143 h | 0.2108 h | 0.5000 h | 0.4969 h |
| W | 0.3810 h | 0.3769 h | 0.6667 h | 0.6631 h |

### 5.2. Reducción de congestión con una fila compartida

Al utilizar una sola fila para alimentar a los dos servidores se obtienen las siguientes reducciones respecto a las dos filas independientes:

| Indicador | Reducción |
|---|---:|
| Probabilidad de espera | 14.28% |
| Número de clientes en fila (Lq) | 57.14% |
| Número de clientes en el sistema (L) | 42.86% |
| Tiempo de espera en fila (Wq) | 57.14% |
| Tiempo total en el sistema (W) | 42.86% |

La relación entre los tiempos de espera de ambas configuraciones es:

\[
\frac{W_{q,B}}{W_{q,A}}=
\frac{1+\rho}{\rho}
\]

Para una utilización de `ρ = 0.75`:

\[
\frac{W_{q,B}}{W_{q,A}}=
\frac{1.75}{0.75}=2.3333
\]

Esto significa que la configuración de dos filas independientes genera aproximadamente 2.33 veces más tiempo de espera que la fila compartida.

---

## 6. Conclusiones

El análisis mediante procesos de nacimiento y muerte permitió determinar el comportamiento estacionario de dos configuraciones de atención con la misma demanda y capacidad de servicio.

Los resultados demuestran que el modelo M/M/2, con una fila compartida por dos servidores, presenta un mejor desempeño que la configuración de dos sistemas M/M/1 independientes.

La principal ventaja de la fila única consiste en aprovechar de manera conjunta la capacidad de atención. De esta manera, ningún servidor permanece desocupado mientras existan clientes esperando, evitando la pérdida de eficiencia ocasionada por la distribución desigual de las filas.

Por otro lado, en la configuración de dos filas independientes puede existir un servidor desocupado mientras los clientes esperan en la fila contigua. Esta situación incrementa tanto la longitud promedio de las filas como los tiempos de espera.

La simulación de eventos discretos permitió validar los resultados analíticos. Los errores relativos se mantuvieron por debajo del 1.7% en la configuración A y del 0.65% en la configuración B, lo que respalda la consistencia entre los modelos matemáticos y la simulación.

### 6.1. Criterio de selección

**Configuración A: Una fila y dos servidores (M/M/2)**

Es la alternativa recomendada cuando se busca:

- Minimizar los tiempos de espera.
- Reducir la longitud promedio de las filas.
- Aprovechar eficientemente los servidores disponibles.
- Mantener una atención equitativa mediante una disciplina FIFO compartida.

**Configuración B: Dos filas y dos servidores (2×M/M/1)**

Puede ser conveniente cuando:

- Existen restricciones físicas para implementar una fila centralizada.
- La utilización del sistema es muy baja.
- Se requiere separar tipos de servicios con tiempos de atención diferentes.

En conclusión, bajo los supuestos de servidores homogéneos, llegadas Poisson y tiempos de servicio exponenciales, la configuración M/M/2 representa la alternativa más eficiente para reducir la congestión y mejorar el desempeño general del sistema.

---

## 7. Herramientas utilizadas

- **AnyLogic:** Construcción y ejecución del modelo de simulación de eventos discretos.
- **Procesos de nacimiento y muerte:** Modelado matemático de los sistemas de colas.
- **Ley de Little:** Cálculo de relaciones entre clientes, tiempos de espera y tasas de llegada.
- **Simulación Monte Carlo:** Validación estadística de los resultados analíticos.
- **Visualización 3D:** Representación del comportamiento de las filas y los servidores.

## 8. Referencia bibliográfica

Taha, H. A. Investigación de operaciones. Sección 18.6: Colas de Poisson especializadas, problema 9, página 627.

---

**Instituto Politécnico Nacional**  
**Simulación 2**
