# Modelamiento 1-D Transiente de Propagación de Fuga Térmica en Módulos de Baterías de Ion-Litio

**Curso:** IIQ2003 — Fenómenos de Transporte  
**Institución:** Departamento de Ingeniería Química y Bioprocesos, Pontificia Universidad Católica de Chile (Segundo Semestre 2026)  
**Profesor:** Felipe Huerta Pérez  
**Integrantes:** Catalina Barañao Guzmán · Grégoire Biallais · Matthew Watson Becerra  

---

## Tabla de contenidos

1. [Descripción general del proyecto](#1-descripción-general-del-proyecto)
2. [Estructura del repositorio](#2-estructura-del-repositorio)
3. [Sistema físico modelado](#3-sistema-físico-modelado)
4. [Esquema gráfico del sistema](#4-esquema-gráfico-del-sistema)
5. [Método numérico utilizado (FTCS)](#5-método-numérico-utilizado-ftcs)
6. [Análisis de independencia de grilla y validación](#6-análisis-de-independencia-de-grilla-y-validación)
7. [Instrucciones para ejecutar el código](#7-instrucciones-para-ejecutar-el-código)
8. [Resultados principales y figuras generadas](#8-resultados-principales-y-figuras-generadas)
9. [Declaración de uso de Inteligencia Artificial](#9-declaración-de-uso-de-inteligencia-artificial)
10. [Referencias](#10-referencias)

---

## 1. Descripción general del proyecto

Las baterías de ion-litio se han consolidado como la tecnología dominante de almacenamiento electroquímico en aplicaciones de alta densidad energética, impulsando más de 20 millones de vehículos eléctricos vendidos a nivel mundial en 2025 [1]. Sin embargo, su elevada densidad energética y el uso de electrolitos inflamables conllevan riesgos severos de seguridad operativa [2], encabezados por el embalamiento o fuga térmica (*thermal runaway*). Este fenómeno ocurre cuando la tasa de generación interna de calor supera la capacidad de disipación al entorno, acelerando reacciones exotérmicas internas que pueden destruir la celda afectada y propagar el fallo en cadena hacia las celdas adyacentes [2, 3]. Además de los riesgos directos para ocupantes y equipos de emergencia, como evidencian eventos de ignición retardada durante el remolque de vehículos eléctricos [4], la combustión de celdas libera gases tóxicos y corrosivos ($\mathrm{HF}$, $\mathrm{HCN}$, $\mathrm{CO}$) y residuos metálicos ($\mathrm{Ni}$, $\mathrm{Co}$, $\mathrm{Mn}$, $\mathrm{Li}$) que contaminan suelos, agua y aire [5, 6]. Frente a ello, el Reglamento Técnico Global (GTR) N.º 20 de la ONU exige al menos 5 minutos de advertencia previa a condiciones peligrosas en cabina [6].

### Relevancia y sustentabilidad en el contexto chileno

En Chile, la transición energética ha acelerado el despliegue de baterías de ion-litio en electromovilidad y minería. El sistema Red Movilidad de Santiago opera cerca de 4.400 buses eléctricos (~68% de la flota) [7], mientras crecen los sistemas de almacenamiento estacionario y flotas mineras eléctricas. En julio de 2026, un seminario conjunto USACH–SERNAGEOMIN advirtió que esta expansión supera la normativa vigente [8], en paralelo a la tramitación de un proyecto de ley de seguridad contra incendios en vehículos eléctricos y recintos con baterías [9]. Asimismo, la preocupación expresada por comunidades como Los Chacayes (San Esteban) refleja que la seguridad térmica también condiciona la aceptación social de la transición energética [10].

Adicionalmente, la diversidad climática chilena varía naturalmente las condiciones operacionales. Según la Dirección Meteorológica de Chile (DMC) [11, 12], las temperaturas promedio de verano abarcan desde 6,9–15,3 °C en Punta Arenas hasta máximas de 24,8 °C en Calama (entorno minero), 25,0 °C en Temuco y 30,4 °C en Santiago (con extremas históricas de 35,6 °C).

Frente a los altos costos computacionales de modelos acoplados CFD+FEM 3-D [13], este proyecto implementa un modelo unidimensional no estacionario en Python que resuelve 2 horas de propagación en pocos segundos, permitiendo dimensionar el espesor crítico de barreras aislantes de fibra cerámica y evaluar el efecto del enfriamiento convectivo bajo distintos climas del país, aportando criterios cuantitativos de diseño útiles para planificar una electromovilidad segura y sustentable.

---

## 2. Estructura del repositorio

```text
.
├── README.md                                  # Documentación completa del proyecto
├── Código Proyecto Grupo 9.ipynb              # Notebook principal (parámetros, resolución FTCS, análisis y validación)
└── figuras/                                   # Gráficos generados por la simulación y esquema del sistema
    ├── esquema_sistema.png
    ├── Evolucion_perfil_incendio_espesor_aislante.png
    ├── Perfil_espacial_final_espesor_aislante.png
    ├── Evolucion_temperatura_y_reacciones_celdas.png
    ├── Evolucion_perfil_incendio_hconv.png
    ├── Grilla_T_xt_espesor_vs_hconv.png
    ├── Retraso_ignicion_celdas.png
    ├── Celdas_incendiadas_vs_espesor.png
    ├── Escenarios_climaticos_Chile_celda2.png
    ├── Independencia_grilla_espacial.png
    ├── Estabilidad_Von_Neumann.png
    └── Validacion_analitica_FTCS.png
```

---

## 3. Sistema físico modelado

### Componentes y fenómeno de transporte

Se modela un módulo de almacenamiento compuesto por $N$ celdas prismáticas comerciales de ion-litio de 100 Ah, dispuestas en serie (espesor $L_c = 50\text{ mm}$ en la dirección de propagación $x$, ancho $W = 175\text{ mm}$ y alto $H = 165\text{ mm}$) [14], separadas por $N-1$ barreras térmicas de manta de fibra cerámica de espesor variable $e_{\text{ais}} \in \{1, 2, 3, 5\}\text{ mm}$ [15, 16]. Como escenario conservador, se combinan las propiedades geométricas y termofísicas de la celda prismática de 100 Ah [14] con la cinética exotérmica de descomposición de celdas NMC111 [6].

El fenómeno de transporte modelado corresponde a conducción de calor 1-D transiente en un medio sólido heterogéneo, con generación química exotérmica no lineal y disipación superficial por convección y radiación. El evento se inicia mediante un abuso térmico en la cara frontal ($x = 0$), aplicando un flujo de calor constante $q_1 = 20\text{ kW/m}^2$ durante $t_{\text{heat}} = 600\text{ s}$ (10 min), representativo de una exposición transitoria a fuego [17]. Al apagar la fuente externa, el calor reactivo se propaga de forma axial a través de celdas y aislantes mientras se disipa hacia el ambiente ($T_\infty$) por el extremo derecho ($x = L$) y las cuatro caras laterales expuestas.

### Justificación del modelo 1-D transiente y supuestos adoptados

* **Validez de la aproximación 1-D:** Las celdas prismáticas presentan una estructura térmica laminar con conductividad en el plano transversal ($k_{y-z} = 20{,}0\,\mathrm{W/(m\cdot K)}$) muy superior a la conductividad en la dirección del espesor ($k_x = 1{,}2\,\mathrm{W/(m\cdot K)}$) [14]. Con $h = 7{,}5\,\mathrm{W/(m^2\cdot K)}$ y $l_0 = W/2 = 0{,}0875\,\mathrm{m}$, el número de Biot transversal es $\mathrm{Bi_{y-z}} = h l_0 / k_{y-z} = 0{,}0328 \ll 0{,}1$, lo que valida despreciar gradientes en $y$ y $z$ frente a la variación axial en $x$ [18].
* **Naturaleza transiente:** Con $\alpha_c = k_x/(\rho_c c_{p,c}) = 4{,}81\times 10^{-7}\text{ m}^2\text{/s}$, el tiempo difusivo en una celda es $t_{\text{dif}} \sim L_c^2/\alpha_c \approx 5{,}2\times 10^3\text{ s}$ (~86 min), mientras que sobre 150 °C las reacciones exotérmicas ocurren en segundos ($t_{\text{rx}} \ll t_{\text{dif}}$), impidiendo asumir estado estacionario.
* **Medio sólido sin transferencia de masa:** Se desprecian la convección interna, la liberación y combustión de gases, así como las deformaciones estructurales.
* **Contacto térmico ideal:** Se desprecia la resistencia térmica de contacto en las interfases celda–aislante.
* **Propiedades termofísicas:** $\rho_c$, $c_{p,c}$, $k_x$, $\rho_{\text{ais}}$ y $c_{p,\text{ais}}$ se asumen constantes. En cambio, la conductividad de la fibra cerámica se modela dependiente de la temperatura, $k_{\text{ais}}(T)$, interpolando linealmente datos del fabricante entre 200 °C y 1200 °C ($0{,}05\text{–}0{,}22\text{ W/(m}\cdot\text{K)}$) [15, 16].
* **Cinética exotérmica simplificada:** Tres reacciones paralelas de primer orden tipo Arrhenius: descomposición de la capa SEI (interfase sólido-electrolito), reacción ánodo–electrolito y descomposición del cátodo NMC [6], ponderadas por la fracción másica reactiva efectiva $w_j$.
* **Pérdidas laterales y radiación de cuerpo gris:** Por cumplirse $\mathrm{Bi_{y-z}} \ll 0{,}1$, el enfriamiento por las cuatro caras periféricas se incorpora como un sumidero volumétrico proporcional a $A_V = 2(W+H)/(WH) = 23{,}55\,\mathrm{m}^{-1}$, con coeficiente convectivo efectivo constante $h$ y radiación de cuerpo gris ($\alpha_{\mathrm{rad}} = \varepsilon$, con $\varepsilon_c = 0{,}32$ [19] y $\varepsilon_{\mathrm{ais}} = 0{,}40$ [20]).
  
### Ecuaciones gobernantes, condiciones iniciales y de borde

El balance diferencial de energía para $T(x,t)$ en el dominio $x \in [0, L]$ con $L = N L_c + (N-1)e_{\text{ais}}$ es:

$$(\rho c_p)(x)\frac{\partial T}{\partial t} = \frac{\partial}{\partial x}\left(k(x,T)\frac{\partial T}{\partial x}\right) + \mu(x)\,\rho_c \sum_{j=1}^{3} w_j\,\Delta H_j\,\frac{\partial \alpha_j}{\partial t} - A_V\Big[h\big(T - T_\infty\big) + \varepsilon(x)\,\sigma\big(T^4 - T_\infty^4\big)\Big]$$

donde $\mu(x) = 1$ en celdas ($\Omega_{\text{celda}}$) y $\mu(x) = 0$ en aislantes ($\Omega_{\text{ais}}$), y las propiedades $(\rho c_p)(x)$, $k(x,T)$ y $\varepsilon(x)$ se definen por tramos según el material. Cada grado de conversión $\alpha_j(x,t) \in [0,1]$ ($j \in \{\text{ánodo, cátodo, SEI}\}$) obedece una cinética de Arrhenius de primer orden:

$$\frac{\partial \alpha_j}{\partial t} = A_j\,\exp\left(-\frac{E_{a,j}}{R\,T}\right)(1 - \alpha_j), \qquad x \in \Omega_{\text{celda}}$$

**Condiciones iniciales (CI):**

$$\text{CI1:}\quad T(x, 0) = T_\infty, \qquad \text{CI2:}\quad \alpha_j(x, 0) = 0 \quad (j = 1, 2, 3)$$

**Condiciones de borde (CB):**

$$\text{CB1 }(x = 0):\quad -\left.k\frac{\partial T}{\partial x}\right\vert{}_{x=0} = q_{\text{in}}(t) = \begin{cases} q_1, & 0 \le t \le t_{\text{heat}} \\ 0, & t > t_{\text{heat}} \end{cases}$$

$$\text{CB2 }(x = L):\quad -\left.k\frac{\partial T}{\partial x}\right\vert{}_{x=L} = h\big(T(L,t) - T_\infty\big) + \varepsilon_c\,\sigma\big(T(L,t)^4 - T_\infty^4\big)$$

### Parámetros principales del sistema

| Símbolo | Descripción | Valor | Unidad | Fuente |
| :--- | :--- | :--- | :--- | :---: |
| $L_c, W, H$ | Espesor, ancho y alto de la celda (100 Ah) | 50; 175; 165 | mm | [14] |
| $\rho_c, c_{p,c}, k_x, k_{y-z}$ | Densidad, calor específico y conductividades de celda | 1856; 1343; 1,2; 20,0 | kg/m³; J/(kg·K); W/(m·K) | [14] |
| $\varepsilon_c, \varepsilon_{\text{ais}}$ | Emisividad de carcasa metálica y aislante | 0,32; 0,40 | — | [19, 20] |
| $\rho_{\text{ais}}, c_{p,\text{ais}}, k_{\text{ais}}(T)$ | Propiedades de manta de fibra cerámica | 128; 1070; 0,05–0,22 | kg/m³; J/(kg·K); W/(m·K) | [15, 16] |
| $e_{\text{ais}}$ | Espesores de barrera aislante evaluados | 1; 2; 3; 5 | mm | Diseño |
| $A_r$ (ánodo, cátodo, SEI) | Factores preexponenciales | $2{,}50\times 10^{13}$; $2{,}55\times 10^{14}$; $2{,}25\times 10^{15}$ | 1/s | [6] |
| $E_{a,r}$ (ánodo, cátodo, SEI) | Energías de activación | 134,9; 159,0; 134,9 | kJ/mol | [6] |
| $\Delta H_r$ (ánodo, cátodo, SEI) | Entalpías de reacción | 1714; 790; 257 | kJ/kg | [6] |
| $w_r$ (ánodo, cátodo, SEI) | Fracciones másicas reactivas efectivas | 0,1380; 0,3379; 0,0276 | — | [6] |
| $q_1, t_{\text{heat}}$ | Flujo y duración de abuso térmico ($x=0$) | 20; 600 | kW/m²; s | [17] |
| $h$ | Coeficiente convectivo efectivo (en análisis de sensib. 5–100) | 7,5 | W/(m²·K) | [19, 20] |
| $T_\infty$ | Temperatura ambiente base (máx. Santiago) | 30,4 (extrema: 35,6) | °C | [11, 12] |
| $R, \sigma$ | Constantes universales de gases y Stefan–Boltzmann | 8,314; $5{,}670\times 10^{-8}$ | J/(mol·K); W/(m²·K⁴) | [21] |

---

## 4. Esquema gráfico del sistema

El siguiente diagrama resume los dominios sólidos ($\Omega_{\text{celda}}$ y $\Omega_{\text{ais}}$), las dimensiones características ($L_c$, $e_{\text{ais}}$), las condiciones iniciales, los flujos de energía en las fronteras ($x = 0$ y $x = L$) y las pérdidas laterales distribuidas ($A_V$, $h$, $\varepsilon$), manteniendo transferencia de masa nula en el modelo 1-D:

![Esquema del sistema modelado](figuras/esquema_sistema.png)

---

## 5. Método numérico utilizado (FTCS)

### 5.1 Fundamento teórico y justificación de la elección

La ecuación de calor (EDP parabólica no lineal con propiedades que varían según el material y la temperatura) acoplada a las tres reacciones de Arrhenius se resolvió mediante el método explícito de diferencias finitas FTCS (*Forward Time–Centered Space*), de primer orden en el tiempo y segundo orden en el espacio ($`\mathcal{O}(\Delta t, \Delta x^2)`$).

Este método resulta adecuado para el problema por cuatro razones principales:

1. Maneja directamente los términos no lineales: Como la radiación ($T^4$), la conductividad del aislante ($`k_{\text{ais}}(T)`$) y las tasas de reacción se calculan con la temperatura del paso actual $m$, no es necesario resolver sistemas iterativos en cada instante.
2. Cálculo rápido: Al implementar el modelo 1-D, simular 2 horas reales con $\Delta x = 0{,}5\text{ mm}$ toma pocos segundos. Esto permite probar rápidamente distintos espesores y escenarios de diseño, algo mucho más lento y costoso en modelos 3-D (CFD+FEM) [13].
3. Considera la transición de materiales: Evaluar la conductividad en el punto medio entre nodos ($k_{i\pm 1/2}$) asegura que el flujo de calor se conserve adecuadamente al cruzar entre una celda y el aislante, sin generar oscilaciones artificiales.
4. Controla la rapidez de reacciones: Actualizar el grado de conversión $\alpha_{j,i}$ con su solución exponencial exacta impide que la rapidez de las reacciones de Arrhenius genere valores irreales ($\alpha_j > 1$) durante el aumento brusco de temperatura.

### 5.2 Discretización término a término

Se construye una malla espacial uniforme de $`N_x = (L / \Delta x_{\text{obj}}) + 1`$ nodos, $`x_i = i\,\Delta x`$ ($`i = 0, \dots, N_x - 1`$) con paso uniforme $`\Delta x = L / (N_x - 1)`$. Al elegir $`\Delta x`$ como divisor exacto de $`L_c = 50\,\mathrm{mm}`$ y $`e_{\text{ais}} \ge 1\,\mathrm{mm}`$, las interfaces celda–aislante coinciden exactamente con nodos de la malla.

**1. Propiedades en el dominio no homogéneo e interfases:**  
Cada intervalo $`[x_i, x_{i+1}]`$ se clasifica como celda o aislante evaluando su punto medio $`x_{i+1/2}`$. La fracción local de celda en cada nodo interior se define como el promedio de sus dos semintervalos adyacentes:

$$
\mu_i = \frac{1}{2}\big(\mathbb{I}_{i-1/2} + \mathbb{I}_{i+1/2}\big) \in \{0,\; 0{,}5,\; 1\}
$$

Así, se obtienen propiedades por nodo $`(\rho c_p)_i = \mu_i \rho_c c_{p,c} + (1-\mu_i)\rho_{\text{ais}} c_{p,\text{ais}}`$ y $`\varepsilon_i = \mu_i \varepsilon_c + (1-\mu_i)\varepsilon_{\text{ais}}`$, mientras que la conductividad se evalúa en puntos medios:

$$
k_{i+1/2}^m =
\begin{cases}
k_x, & x_{i+1/2} \in \Omega_{\text{celda}} \\
k_{\text{ais}}\!\left(\tfrac{1}{2}(T_i^m + T_{i+1}^m)\right), & x_{i+1/2} \in \Omega_{\text{ais}}
\end{cases}
$$

**2. Término acumulativo (diferencia progresiva en el tiempo):**

$$
(\rho c_p)_i \left.\frac{\partial T}{\partial t}\right|_{i}^{m} \approx (\rho c_p)_i\,\frac{T_i^{m+1} - T_i^m}{\Delta t}
$$

**3. Término conductivo (diferencias centradas en el espacio):**

$$
\left.\frac{\partial}{\partial x}\!\left(k(x,T)\frac{\partial T}{\partial x}\right)\right|_{i}^{m} \approx \frac{k_{i+1/2}^m\big(T_{i+1}^m - T_i^m\big) - k_{i-1/2}^m\big(T_i^m - T_{i-1}^m\big)}{\Delta x^2}
$$

**4. Término de generación química (integración exponencial exacta por paso):**  
Se tiene la tasa de reacción $`k_{r,j,i}^m = A_j\exp\!\left(-E_{a,j}/(R T_i^m)\right)\cdot\text{mask}_i`$ durante un paso $`\Delta t`$, con lo que la EDO de primer orden $`\frac{d\alpha_j}{dt} = k_{r,j,i}^m(1-\alpha_j)`$ se integra exactamente:

$$
\alpha_{j,i}^{m+1} = 1 - \big(1 - \alpha_{j,i}^m\big)\exp\!\big(-k_{r,j,i}^m\,\Delta t\big), \qquad \Delta\alpha_{j,i}^m = \alpha_{j,i}^{m+1} - \alpha_{j,i}^m
$$

La contribución térmica exacta en el paso resulta:

$$
\Delta T_{\text{reac},i}^m = \sum_{j=1}^{3} d_{i,j}\,\Delta\alpha_{j,i}^m, \qquad d_{i,j} = \frac{\mu_i\,\rho_c\,w_j\,\Delta H_j}{(\rho c_p)_i}
$$

**5. Término de pérdidas laterales (convección y radiación distribuidas):**

$$
\Delta T_{\text{pérdidas},i}^m = -\frac{\Delta t\,A_V}{(\rho c_p)_i}\Big[h\big(T_i^m - T_\infty\big) + \sigma\,\varepsilon_i\big((T_i^m)^4 - T_\infty^4\big)\Big]
$$

**6. Ecuación explícita de actualización en nodos interiores** ($`1 \le i \le N_x - 2`$):

$$
T_i^{m+1} = a_i^m\,T_{i+1}^m + b_i^m\,T_i^m + c_i^m\,T_{i-1}^m + \sum_{j=1}^{3} d_{i,j}\,\Delta\alpha_{j,i}^m + \Delta T_{\text{pérdidas},i}^m
$$

donde:

$$
a_i^m = \frac{k_{i+1/2}^m\,\Delta t}{(\rho c_p)_i\,\Delta x^2}, \qquad c_i^m = \frac{k_{i-1/2}^m\,\Delta t}{(\rho c_p)_i\,\Delta x^2}, \qquad b_i^m = 1 - a_i^m - c_i^m
$$

**7. Discretización de condiciones de borde (segundo orden en el espacio):**

Para el borde en $`x = 0`$ (diferencia progresiva de 3 puntos), $`\left.\frac{\partial T}{\partial x}\right|_{0} \approx \frac{-3T_0 + 4T_1 - T_2}{2\Delta x} = -\frac{q_1(t)}{k_{1/2}}`$, despejando:

$$
T_0^{m+1} = \frac{4T_1^{m+1} - T_2^{m+1} + 2\Delta x\,q_1(t)/k_{1/2}}{3}
$$

Para el borde en $`x = L`$ (diferencia regresiva de 3 puntos con radiación linealizada), factorizando $`T_N^4 - T_\infty^4 = (T_N + T_\infty)(T_N^2 + T_\infty^2)(T_N - T_\infty)`$ para evitar iteraciones, mediante $`h_{\text{rad}}^m = \sigma\varepsilon_c(T_N^m + T_\infty)((T_N^m)^2 + T_\infty^2)`$:

$$
T_N^{m+1} = \frac{\dfrac{4k_L}{2\Delta x}T_{N-1}^{m+1} - \dfrac{k_L}{2\Delta x}T_{N-2}^{m+1} + (h + h_{\text{rad}}^m)\,T_\infty}{h + h_{\text{rad}}^m + \dfrac{3k_L}{2\Delta x}}
$$

### 5.3 Estabilidad de Von Neumann y paso temporal dinámico

Para difusión pura homogénea, el análisis de estabilidad de Von Neumann evalúa el factor de amplificación $G(\beta)$ para cada modo espacial $\beta \in [0,\pi]$, donde $r = \alpha\,\Delta t / \Delta x^2$ es el número de Fourier de malla [23]. La condición $\vert{}G(\beta)\vert{} \le 1$ impone el límite estándar $r \le 0{,}5$.

![Análisis de estabilidad de Von Neumann](figuras/Estabilidad_Von_Neumann.png)

Al incorporar conductividad no homogénea variable $k(x,T)$ y pérdidas superficiales linealizadas $h_{\text{eff},i} = A_V\big(h + 4\sigma\varepsilon_i (T_i^m)^3\big)$, se generaliza esta condición exigiendo la no negatividad del coeficiente diagonal ($b_i^m \ge 0$, verificado en el código con `assert b.min() >= 0`) y actualizando $\Delta t$ cada 100 iteraciones:

$$\Delta t_{\max} = \min_{i} \left(\frac{(\rho c_p)_i\,\Delta x^2}{k_{i-1/2} + k_{i+1/2} + h_{\text{eff},i}\,\Delta x^2}\right), \qquad \Delta t = 0{,}70\,\Delta t_{\max}$$

---

## 6. Análisis de independencia de grilla y validación

### 6.1 Independencia temporal y espacial

La convergencia numérica se evaluó en un escenario exigente con propagación efectiva a la celda 2 ($N = 5$ celdas, $e_{\text{ais}} = 1\text{ mm}$, $h = 7{,}5\text{ W/(m}^2\cdot\text{K)}$, $T_\infty = 30{,}4\text{ °C}$, $t = 25\text{ min}$).

* Se comparan las variables de salida del perfil final $T(x)$, la temperatura máxima $T_{\max}$ y el tiempo de ignición de la celda 2 ($t_{\text{ign}}$ C2, criterio $T > 200\text{ °C}$).
* Se adopta el criterio de convergencia $\text{RMSE} < 1{,}0\text{ K}$ sobre el perfil $T(x)$, interpolado respecto de la resolución más fina y variación de $t_{\text{ign}}$ C2 $< 0{,}5\text{ min}$.

**Convergencia temporal** (fijando $\Delta x = 0{,}50\text{ mm}$, referencia `factor_dt = 0.25`):

| `factor_dt` | $T_{\max}$ [°C] | Error máx. [K] | RMSE [K] |
| :---: | :---: | :---: | :---: |
| 0,90 | 397,37 | 1,038 | 0,3350 |
| **0,70 (elegido)** | **397,32** | **0,807** | **0,2771** |
| 0,50 | 397,25 | 0,498 | 0,1865 |
| 0,25 (referencia) | 397,15 | 0,000 | 0,0000 |

**Convergencia espacial** (fijando `factor_dt = 0.70`, referencia $\Delta x = 0{,}25\text{ mm}$):

| $\Delta x$ [mm] | $N_x$ | $t_{\text{ign}}$ C2 [min] | $T_{\max}$ [°C] | Error máx. [K] | RMSE [K] |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 1,00 | 255 | 16,68 | 398,59 | 7,83 | 2,67 |
| **0,50 (elegido)** | **509** | **16,50** | **397,32** | **2,57** | **0,90** |
| 0,25 (referencia) | 1017 | 16,33 | 396,76 | 0,00 | 0,00 |

![Independencia de grilla espacial](figuras/Independencia_grilla_espacial.png)

Finalmente, se adopta **$\Delta x = 0{,}50\text{ mm}$** con **`factor_dt = 0.70`**. Al refinar de $1{,}00$ a $0{,}50\text{ mm}$, el error máximo cae un 67,2% (de $7{,}83\text{ K}$ a $2{,}57\text{ K}$, menor al 0,7% del salto térmico), el RMSE es menor a $1\text{ K}$ ($0{,}90\text{ K}$) y $t_{\text{ign}}$ C2 varía apenas $0{,}17\text{ min}$. Refinar a $0{,}25\text{ mm}$ multiplicaría por aproximadamente $\times8$ el costo computacional (al ser $\Delta t \propto \Delta x^2$ y $N_x \propto 1/\Delta x$) sin cambios relevantes en los resultados físicos registrados.

### 6.2 Validación analítica (sólido semi-infinito)

Desactivando las reacciones, pérdidas periféricas y la presencia de aislantes en la función `FTCS()`, se contrastó la resolución implementada frente a la solución exacta de conducción 1-D en un medio sólido semi-infinito, con flujo constante $q_0 = 5\text{ kW/m}^2$ durante $t = 300\text{ s}$ ($\delta \sim \sqrt{\alpha_c t} = 1{,}2025\text{ cm} \ll L_x = 25\text{ cm}$), obtenida por analogía calor–masa a partir de la solución de semejanza con flux másico fijo [22]:

$$
T(x,t) = T_0 + \frac{q_0}{k}\left[2\sqrt{\frac{\alpha_c t}{\pi}}\exp\left(-\frac{x^2}{4\alpha_c t}\right) - x\,\mathrm{erfc}\left(\frac{x}{2\sqrt{\alpha_c t}}\right)\right]
$$

Se obtuvo $T_{\text{num}}(0) = T_{\text{ana}}(0) = 86{,}91\text{ °C}$, con **$\text{RMSE} = 0{,}0011\text{ K}$** y error máximo de **$0{,}0055\text{ K}$** ($0{,}010\%$ de $\Delta T_{\max}$), verificando que la implementación numérica es adecuada.

![Validación analítica FTCS](figuras/Validacion_analitica_FTCS.png)

---

## 7. Instrucciones para ejecutar el código

### 7.1 Requisitos y versiones

El notebook fue desarrollado y verificado con las siguientes versiones (compatible con Python $\ge 3.10$):

| Componente | Versión verificada | Propósito |
| :--- | :---: | :--- |
| **Python** | `3.14.4` | Lenguaje de ejecución |
| **NumPy** | `2.4.4` | Operaciones vectorizadas y arreglos 1-D |
| **SciPy** | `1.17.1` | Función `erfc` para validación analítica |
| **Matplotlib** | `3.10.9` | Generación y exportación de figuras (`dpi=300`) |
| **Jupyter / VS Code** | — | Entorno de ejecución del notebook `.ipynb` |

### 7.2 Instalación y ejecución paso a paso

1. **Clonar el repositorio:**
   ```bash
   git clone https://github.com/mwatsonb/grupo_9_fenomenos_de_transporte.git
   cd grupo_9_fenomenos_de_transporte
   ```
2. **Instalar dependencias**:
   ```bash
   pip install numpy scipy matplotlib jupyter
   ```
3. **Abrir y ejecutar el notebook:**
   Abrir `Código Proyecto Grupo 9.ipynb` en Jupyter Notebook y seleccionar **Restart & Run All** (*Reiniciar y ejecutar todo*).
4. **Orden de ejecución de las secciones:**
   * **Sección 1:** Importación de librerías, creación automática de la carpeta `figuras/` y registro de versiones.
   * **Sección 2:** Definición de parámetros geométricos, climáticos, de convección, radiación, cinéticos y del aislante.
   * **Sección 3:** Definición de las funciones de la resolución FTCS.
   * **Sección 4:** Ejecución de simulaciones paramétricas (espesor de aislante, progresión de la cinética, coeficiente $h$, grilla combinada y escenarios climáticos nacionales).
   * **Sección 5:** Independencia de grilla temporal y espacial, análisis de Von Neumann y validación analítica.

Todas las figuras se guardan automáticamente en la carpeta `figuras/` sin requerir modificar rutas o parámetros.

### 7.3 Principales funciones implementadas

| Función | Rol dentro de la simulación |
| :--- | :--- |
| `k_aislante_T(T)` | Interpola linealmente la conductividad térmica del aislante $k_{\text{ais}}(T)$ [W/(m·K)]. |
| `inicializar_sistema(...)` | Genera la malla uniforme `x_nodes`, la máscara de intervalos de celda `cel_int`, la fracción local `mu` y la máscara de reacción `mask`. |
| `coeficientes(...)` | Evalúa propiedades efectivas en nodos/puntos medios, calcula $\Delta t_{\max}$ dinámico y retorna los coeficientes FTCS `a, b, c, d`. |
| `Reaccion(...)` | Actualiza las conversiones químicas $\alpha_j$ (ánodo, cátodo, SEI) por integración exponencial exacta. |
| `CI(Nx, T_inf)` | Inicializa el perfil uniforme de temperatura $T_\infty$ con conversiones nulas (condiciones iniciales). |
| `CB(...)` | Aplica las condiciones de borde de segundo orden en $x = 0$ (flujo de abuso térmico) y $x = L$ (convección + radiación). |
| `FTCS(...)` | Integrador temporal principal; ejecuta el ciclo explícito, verifica la estabilidad (`assert b.min() >= 0`) y guarda resultados cada `write_interval`. |
| `calcular_tiempos_ignicion(...)` | Calcula el tiempo de ignición ($T > 200\text{ °C}$) y $T_{\max}$ en el centro geométrico de cada celda. |

---

## 8. Resultados principales y figuras generadas

### 8.1 Efecto del espesor del aislante (10 celdas, Santiago 30,4 °C, 120 min)

| Espesor aislante [mm] | Celdas incendiadas (120 min) | $t_{\text{ign}}$ Celda 2 [min] | $T_{\max}$ Celda 2 [°C] |
| :---: | :---: | :---: | :---: |
| 1 | 10 / 10 | 16,50 | 452,9 |
| 2 | 4 / 10 | 44,33 | 489,6 |
| **3** | **1 / 10** | **No propaga** | **97,4** |
| 5 | 1 / 10 | No propaga | 81,0 |

![Evolución espacio-temporal por espesor de aislante](figuras/Evolucion_perfil_incendio_espesor_aislante.png)

Se valida la situación física y la importancia en temas de sustentabilidad. Conforme a la ley de Fourier, aumentar el espesor de fibra cerámica eleva la resistencia conductiva entre celdas. Pasar de 1 mm a 2 mm retrasa la ignición de la segunda celda en 27,8 min (superando ampliamente el margen exigido de 5 min [6]), mientras que un espesor de 3 mm contiene completamente el fallo en la celda 1, evitando el 80–90% de la energía exotérmica y las emisiones tóxicas potenciales del módulo.

### 8.2 Efecto simultáneo de aislamiento y enfriamiento convectivo (5 celdas, 90 min)

![Celdas comprometidas según espesor y convección](figuras/Celdas_incendiadas_vs_espesor.png)

Se concluye una implicancia física relevante. Con convección natural ($h = 5{,}0\text{–}7{,}5\text{ W/(m}^2\cdot\text{K)}$), la contención total en la celda 1 requiere 3 mm de aislante (reducción del 80% de celdas comprometidas frente a 1 mm), sin mejora adicional al pasar a 5 mm. En cambio, con convección forzada moderada ($h = 15{,}0\text{ W/(m}^2\cdot\text{K)}$), basta 2 mm para contener la propagación en cadena, reduciendo volumen y masa del paquete.

### 8.3 Impacto de los escenarios climáticos de Chile (5 celdas, 1 mm, 60 min)

| Escenario climático (DMC) | $T_\infty$ [°C] | Celdas incendiadas (60 min) | $t_{\text{ign}}$ Celda 2 [min] |
| :--- | :---: | :---: | :---: |
| Punta Arenas (mín.) | 6,9 | 3 / 5 | 39,67 |
| Punta Arenas (máx.) | 15,3 | 3 / 5 | 25,67 |
| Calama (máx.) | 24,8 | 4 / 5 | 19,17 |
| Temuco (máx.) | 25,0 | 4 / 5 | 19,00 |
| Santiago (máx.) | 30,4 | 5 / 5 | 16,50 |
| Santiago (extrema) | 35,6 | 5 / 5 | 14,17 |

![Escenarios climáticos de Chile en celda 2](figuras/Escenarios_climaticos_Chile_celda2.png)

Es posible observar que entre la temperatura mínima de Punta Arenas y una ola de calor extrema en Santiago, el menor gradiente de enfriamiento y la mayor temperatura inicial adelantan la ignición de la celda 2 en 25,5 min, y elevan las celdas comprometidas en una hora de 3 a 5, evidenciando la necesidad de dimensionar protecciones térmicas según el clima más severo en cada zona del país.

### 8.4 Catálogo de archivos en `figuras/`

| Archivo | Contenido principal |
| :--- | :--- |
| `figuras/esquema_sistema.png` | Diagrama físico del módulo 1-D con dominios, flujos, condiciones iniciales y de borde. |
| `figuras/Evolucion_perfil_incendio_espesor_aislante.png` | Mapas espacio-temporales $T(x,t)$ para 1, 2, 3 y 5 mm (10 celdas, 120 min). |
| `figuras/Perfil_espacial_final_espesor_aislante.png` | Perfiles espaciales $T(x)$ en $t = 120\text{ min}$ según espesor de aislante. |
| `figuras/Evolucion_temperatura_y_reacciones_celdas.png` | Acoplamiento entre temperatura y conversiones $\alpha_j$ en celdas 1, 2 y 5 ($e_{\text{ais}} = 1\text{ mm}$). |
| `figuras/Evolucion_perfil_incendio_hconv.png` | Sensibilidad de $T(x,t)$ frente a $h \in [5, 100]\text{ W/(m}^2\cdot\text{K)}$ (5 celdas, 1 mm). |
| `figuras/Grilla_T_xt_espesor_vs_hconv.png` | Matriz $3\times 3$ combinando $e_{\text{ais}} \in \{1,2,3\}\text{ mm}$ y $h \in \{5;\;7{,}5;\;15\}\text{ W/(m}^2\cdot\text{K)}$. |
| `figuras/Retraso_ignicion_celdas.png` | Tiempos de ignición celda a celda ($T > 200\text{ °C}$) según el régimen convectivo. |
| `figuras/Celdas_incendiadas_vs_espesor.png` | Número total de celdas comprometidas en 90 min según $e_{\text{ais}}$ y $h$. |
| `figuras/Escenarios_climaticos_Chile_celda2.png` | Temperatura en el centro de la celda 2 bajo seis condiciones climáticas chilenas. |
| `figuras/Independencia_grilla_espacial.png` | Comparación de perfiles $T(x)$ para $\Delta x = 1{,}00;\; 0{,}50\text{ y }0{,}25\text{ mm}$. |
| `figuras/Estabilidad_Von_Neumann.png` | Factor de amplificación $\|G(\beta)\|$ para distintos números de Fourier de malla $r$. |
| `figuras/Validacion_analitica_FTCS.png` | Contraste entre resolución numérica FTCS y solución analítica en medio semi-infinito ($t = 300\text{ s}$). |

---

## 9. Declaración de uso de Inteligencia Artificial

Durante el desarrollo de este proyecto se utilizaron herramientas de IA (puntualmente Google Gemini y ChatGPT) como apoyo técnico y soporte para: (i) revisión, corrección de errores y documentación del código en Python; (ii) verificación de la consistencia matemática del esquema FTCS y del análisis de estabilidad; (iii) estructuración y edición de estilo del archivo `README.md` y del informe en LaTeX; (iv) generación de tablas, gráficos y esquemas del sistema físico y presentación de resultados. Todos los supuestos físicos, parámetros bibliográficos, ejecuciones numéricas, figuras y resultados fueron revisados, validados y asumidos por los miembros del equipo.

---

## 10. Referencias

[1] International Energy Agency (IEA). *Global EV Outlook 2026: Trends in Electric Cars*. 2026. Disponible en: https://www.iea.org/reports/global-ev-outlook-2026/trends-in-electric-cars  
[2] Sanz Grau, B. *Estudio computacional del fenómeno de fuga térmica en módulos de baterías de ion-litio para aplicaciones aeronáuticas*. Universitat Politècnica de València, 2026. Disponible en: https://riunet.upv.es/server/api/core/items/5ce422cf-d678-42c0-8c5f-8e575b17b97b  
[3] Niu, H., Chen, C., Ji, D., Li, L., Li, Z., Liu, Y., y Huang, X. Thermal-runaway propagation over a linear cylindrical battery module. *Fire Technology*, 2020, 56(6), 2491–2507. https://doi.org/10.1007/s10694-020-00976-0  
[4] Moeller, K. *Rancho Cordova battery fire highlights growing challenges for firefighters as lithium-ion use expands*. CBS Sacramento, 11 de diciembre de 2026. Disponible en: https://www.cbsnews.com/sacramento/news/lithium-ion-batteries-posing-greater-risk-for-firefighters-as-technology-widens/  
[5] Wierling, C., Lott, S., Gelner, A. D., Krüger, S., Rappsilber, T., Raspe, T., y Schweiger, H.-G. Assessment of hazardous substance exposure during electric vehicle fires. *Fire*, 2026, 9(9), 401. https://doi.org/10.3390/fire9090401  
[6] Cai, T. *Detection of Lithium-ion Battery Failure and Thermal Runaway*. Tesis doctoral, University of Michigan, 2021. Disponible en: https://deepblue.lib.umich.edu/handle/2027.42/169734  
[7] Ministerio de Transportes y Telecomunicaciones (MTT). *Principales hitos de gestión 2022–2026*. Gobierno de Chile, 9 de marzo de 2026. Disponible en: https://mtt.gob.cl/avances-mtt-2022-2026/  
[8] Departamento de Ingeniería en Minas, Universidad de Santiago de Chile. *DIMIN USACH organiza seminario sobre brechas regulatorias y seguridad en el uso de las baterías de litio*. 13 de julio de 2026. Disponible en: https://dimin.usach.cl/2026/07/13/dimin-usach-organiza-seminario-sobre-brechas-regulatorias-y-seguridad-en-el-uso-de-las-baterias-de-litio/  
[9] Diario Constitucional. *Proyecto de ley busca implementar medidas de seguridad contra incendios de vehículos eléctricos*. 12 de enero de 2026. Disponible en: https://www.diarioconstitucional.cl/2026/01/12/proyecto-de-ley-busca-implementar-medidas-de-seguridad-contra-incendios-de-vehiculos-electricos/  
[10] Preludio Radio. *Vecinos de Los Chacayes alertan sobre riesgos de proyecto de baterías de litio y piden apoyo a municipios*. Disponible en: https://www.preludioradio.cl/vecinos-de-los-chacayes-alertan-sobre-riesgos-de-proyecto-de-baterias-de-litio-y-piden-apoyo-a-municipios/  
[11] Dirección Meteorológica de Chile (DMC). *Boletín Climatológico Mensual, enero 2026*. Dirección General de Aeronáutica Civil, 2026. Disponible en: https://climatologia.meteochile.gob.cl/publicaciones/boletinClimatologicoMensual/boletinClimatologicoMensual202601.pdf  
[12] Dirección Meteorológica de Chile (DMC). *Temperatura Histórica Mensual — Estación Quinta Normal (330020)*. Disponible en: https://climatologia.meteochile.gob.cl/application/historico/temperaturaHistoricaMes/330020/1  
[13] Huang, C., Wretman, H., y Andersson, P. A coupled thermal runaway and fire dynamics model for a 100 Ah cylindrical lithium-ion battery module. *Fire Technology*, 2026, 62, 92. https://doi.org/10.1007/s10694-026-01924-0  
[14] Cao, W., Zhou, Y., Kuang, Z., Sun, W., Wu, H., y Dong, T. Multi-scale modelling of battery cooling systems for grid frequency regulation with high C-rate amplitude and non-uniform cell heat generation. *Scientific Reports*, 2025, 15(1), 6508. https://doi.org/10.1038/s41598-025-91142-5  
[15] TY Materials. *Ceramic Fiber Blanket — Technical Specifications*. Disponible en: https://tymaterials.com/products/ceramic-fiber/ceramic-fiber-blanket/  
[16] Calvo Sealing. *Technical Data Sheet: Ceramic Fiber Blanket (ICP/MCA)*. Disponible en: https://calvosealing.com/wp-content/uploads/tds-icp_mca_en.pdf  
[17] Kang, S., Kwon, M., Choi, J. Y., y Choi, S. Full-scale fire testing of battery electric vehicles. *Applied Energy*, 2023, 332, 120497. https://doi.org/10.1016/j.apenergy.2022.120497  
[18] Hatchard, T. D., MacNeil, D. D., Basu, A., y Dahn, J. R. Thermal model of cylindrical and prismatic lithium-ion cells. *Journal of The Electrochemical Society*, 2001, 148(7), A755–A761.  
[19] Hatchard, T. D., Trussler, S., y Dahn, J. R. Importance of heat transfer by radiation in Li-ion batteries during thermal abuse. *Electrochemical and Solid-State Letters*, 2000, 3(7), 305–308.  
[20] Bergman, T. L., Lavine, A. S., Incropera, F. P., y DeWitt, D. P. *Fundamentals of Heat and Mass Transfer*. 7.ª ed., John Wiley & Sons, 2011.  
[21] National Institute of Standards and Technology (NIST). *CODATA Internationally Recommended Values of the Fundamental Physical Constants*. Disponible en: https://physics.nist.gov/cuu/Constants/  
[22] Deen, W. M. *Analysis of Transport Phenomena*. 2.ª ed., Oxford University Press, 2012, §§4.1–4.2, pp. 113–120.  
[23] Massachusetts Institute of Technology (MIT), Department of Mathematics. *Von Neumann Stability Analysis (18.300 Lecture Notes)*. Disponible en: https://math.mit.edu/classes/18.300/Notes/Notes_vNSA.pdf
