# Modelo matemático

Esta sección reúne la formulación matemática de `mGFD` para investigadores, estudiantes de posgrado y lectores que deseen consultar las ecuaciones exactas. No necesitas leer esta página para usar la librería; si buscas ejemplos prácticos, empieza en [Tu primera EDP (5 min)](../getting-started/first-pde.md) o en [Conceptos básicos](../getting-started/concepts.md).

Las demostraciones completas y derivaciones detalladas se encuentran en [Tinoco-Guerrero et al. (2025)](https://doi.org/10.1016/j.camwa.2025.07.034) y en el [Portal de metodología de mGFD-research](https://gstinoco.github.io/mGFD-research/es/methodology/).

## 1. Operador diferencial lineal general

Un operador diferencial espacial de segundo orden $L$ tiene la forma

$$
L u = A u_{xx} + B u_{xy} + C u_{yy} + D u_x + E u_y + F u,
$$

que en `PDE(operator=...)` se expresa como el vector de 6 elementos `[D, E, 2*A, B, 2*C, F]`. Los factores `2` en $u_{xx}$ y $u_{yy}$ compensan los coeficientes $\frac{1}{2}\Delta x^2$ y $\frac{1}{2}\Delta y^2$ del desarrollo de Taylor. Cuando `spatial_order=4`, `operator` también acepta vectores de 14 o 15 entradas para operadores directos de cuarto orden como el operador biarmónico $\nabla^4 u + \sigma u$.

El parámetro `order` controla el orden temporal:

| `order` | EDP continua | Integrador implícito predeterminado |
| :---: | :--- | :--- |
| `0` | $L u = F_{\text{source}}$ | Solución directa o precondicionada del sistema disperso |
| `1` | $u_t = L u + F_{\text{source}}$ | Crank-Nicolson ($\theta = 0.5$) en `O(h^2)`; `BDF4` en `O(h^4)` (`time_scheme="auto"`) |
| `2` | $u_{tt} + \eta u_t = L u + F_{\text{source}}$ | Newmark trapezoidal ($\beta = 0.25$) / HHT-$\alpha$ ($\alpha = 0.0$) + filtro $F_3$ |

## 2. Operadores de Taylor SVD de Moore-Penrose sin parámetros

Alrededor de cada nodo $p_i = (x_i, y_i)$, `find_neighbors_balanced` selecciona una estrella equilibrada por cuadrantes $\{p_j\}_{j=1}^{n_i}$ y aproxima $L u(p_i)$ como

$$
L_0 u(p_i) = \Gamma_0 u(p_i) + \sum_{j=1}^{n_i} \Gamma_j u(p_j), \qquad \Gamma_0 = F(p_i) - \sum_{j=1}^{n_i} \Gamma_j.
$$

Al dividir los desplazamientos relativos entre el radio local de la estrella $r_{\max} = \max_j \|p_j - p_i\|_2$ se obtienen coordenadas adimensionales $\hat{x}_j = (x_j - x_i) / r_{\max}$ y $\hat{y}_j = (y_j - y_i) / r_{\max}$. Igualar los términos de Taylor hasta grado 2 (o grado 4) da lugar a un sistema subdeterminado escalado por filas $\hat{M} \boldsymbol{\Gamma} = \hat{\boldsymbol{\beta}}$, resuelto de forma directa mediante la pseudoinversa SVD de norma euclidiana mínima:

$$
\boldsymbol{\Gamma} = \hat{M}^+ \hat{\boldsymbol{\beta}} = \arg\min_{\hat{M}\boldsymbol{\Gamma} = \hat{\boldsymbol{\beta}}} \|\boldsymbol{\Gamma}\|_2.
$$

Esta formulación no emplea parámetros de forma radial y es invariante ante dilataciones uniformes de coordenadas. Toda fila aceptada verifica un residuo escalado de momentos $\le 10^{-6}$; sobre datos suaves con norma escalada de pesos $R^r \sum_j |\Gamma_j|$ acotada ($r$ es el orden de la derivada), la reproducción exacta hasta grado polinomial $q$ deja un defecto local $O(h^{q+1-r})$. Las filas degradadas no reproducen polinomios cuárticos, y cualquier estrella que falle los momentos en todos los grados admisibles se amplía o lanza un `ValueError` con los índices fallidos.

## 3. Cascada de estabilidad de Lebesgue en cuarto orden

Con `spatial_order=4`, `mGFD` resuelve un sistema de Taylor de 14 monomios (`nvec=25` por defecto). Junto a puntas estrechas o islas muy próximas, una estrella cargada hacia un lado puede generar coeficientes con signos alternantes. Cada fila difusiva o elíptica comprueba $\Gamma_0 < 0$ y la razón local de Lebesgue:

$$
\Lambda_i = \frac{1}{|\Gamma_0|} \sum_{j=1}^{n_i} |\Gamma_j| \le \Lambda_{\max},
$$

con $\Lambda_{\max} = 6.0$ en el interior (`ORDER4_LEBESGUE_MAX`) y, en la ruta algebraica de Neumann sin nodo fantasma, $\Lambda_{\max} = 1.5$ en estrellas que tocan nodos de Neumann (`ORDER4_NEUMANN_LEBESGUE_MAX`) para reducir la retroalimentación en el complemento de Schur (además de `ORDER2_DEG3_LEBESGUE_MAX` en mejoras cúbicas dentro de `O2`). Cuando el operador no contiene derivadas de tercer ni cuarto orden, todo candidato que rebasa esta cota desciende de manera individual a un operador cúbico de 9 monomios y, si hace falta, al respaldo final SVD de segundo orden compatible en momentos. Ese respaldo de grado 2 omite de manera deliberada los filtros de Lebesgue y de signo diagonal para no descartar ninguna fila interior. En la ruta predeterminada con nodo fantasma, `assemble_operator_matrix` se invoca sin `bc_types` y `apply_ghost_neumann` aplica su propia pasada interior (`2.5` / `1.5`, Sección 4). Como $\Lambda_{\max} > 1$ todavía permite que un disco de Gershgorin cruce el eje imaginario, esta guarda descarta pesos extremos sin garantizar $\max \operatorname{Re}(\lambda) < 0$ ni exactitud global de cuarto orden en toda geometría.

## 4. Eliminación de nodo fantasma para fronteras de Neumann

Las normales unitarias exteriores $\hat{n}_i = (n_x, n_y)$ se calculan en `estimate_cloud_normals` mediante árboles KD separados para el borde exterior (`flag = 1`) y las islas (`flag = 2`). En arcos suaves se aplica ajuste cuadrático local ($O(h^2)$) y en esquinas agudas se usa la bisectriz geométrica.

En cada nodo de Neumann $p_i \in \Gamma_N$ de una EDP difusiva o hiperbólica, `apply_ghost_neumann` introduce un nodo virtual exterior $p_i^* = p_i + h_i \hat{n}_i$ y construye los operadores SVD de Taylor tanto para $L u(p_i)$ como para la derivada normal sobre $\{p_i^*\} \cup \mathcal{S}_i$:

$$
L_0 u(p_i) = g_0 u_i + \sum_{j \in \mathcal{S}_i} g_j u_j + g_* u_*, \qquad \frac{\partial u}{\partial \hat{n}}(p_i) \approx a_0 u_i + \sum_{j \in \mathcal{S}_i} a_j u_j + a_* u_* = g_N(p_i).
$$

Al despejar $u_*$ de manera algebraica resulta una fila de frontera del mismo tamaño $m \times m$, sin añadir incógnitas:

$$
L_0 u(p_i) = (g_0 - c_i a_0) u_i + \sum_{j \in \mathcal{S}_i} (g_j - c_i a_j) u_j + c_i g_N(p_i), \qquad c_i = \frac{g_*}{a_*}.
$$

Cada fila verifica signos físicos de flujo, razón de Lebesgue ($\Lambda_i \le 2.5$) y dominancia de Gershgorin en el subbloque de Neumann; en puntas extremas cae por fila a un operador direccional de suma cero. Después de ensamblar esas filas, `apply_ghost_neumann` ejecuta una segunda pasada sobre el interior que acota las estrellas `O4` adyacentes a nodos Neumann normales en $\Lambda_{\max} = 2.5$ (`GHOST_INTERIOR_NEUMANN_LEBESGUE_MAX`) y cualquier estrella interior que toque un respaldo algebraico de flujo en $\Lambda_{\max} = 1.5$ (`GHOST_FALLBACK_INTERIOR_LEBESGUE_MAX`), descendiendo también al respaldo de grado 2 sin cota cuando resulta necesario. En problemas estacionarios de Neumann puro con espacio nulo constante (como un laplaciano con flujo puro, que tiene modo cero antes de fijar la norma), `mGFD` fija un nodo de referencia ($u(p_0) = 0$) y reporta por separado el residuo original sin fijar para detectar datos incompatibles (los operadores con reacción como $\Delta u - u = f$ quedan sin fijar).

## 5. Advección upwind por separación de operadores

En advección-difusión con `upwind=True`, `assemble_operator_matrix` divide el operador en $L u = (A u_{xx} + B u_{xy} + C u_{yy} + F u) + (D u_x + E u_y)$. Difusión y reacción se ensamblan sobre estrellas equilibradas en todas direcciones, mientras las primeras derivadas advectivas se ensamblan sobre el semiplano aguas arriba ($\vec{v}(p_i) \cdot (\Delta x_j, \Delta y_j) \le 0$) y ambas matrices se suman en el mismo operador disperso $K$.

## 6. Filtro resolvente de tercer orden para ondas y simetrización opcional

En grafos $k$-NN sobre nubes irregulares, entre 18% y 24% de las aristas son unidireccionales y producen una parte antisimétrica $K_{\text{skew}} = \frac{1}{2}(K - K^T) \ne 0$. Los modos de alta frecuencia aparecen en pares complejos conjugados $\lambda = -\mu \pm i \omega$ cuya tasa semidiscreta de crecimiento en la ecuación de onda es $\operatorname{Re}(\sqrt{\lambda}) \approx |\omega| / (2\sqrt{\mu}) \propto c/h > 0$.

Por defecto (`symmetric=False`, `wave_filter=True`), cada paso implícito de Newmark/HHT aplica sobre la velocidad un filtro resolvente real de tercer orden sin parámetros libres:

$$
R = (I - \tau_f K)^{-1}, \qquad \tau_f = \frac{h_{\text{avg}}^2}{c^2}, \qquad F_3(\mathbf{v}) = 3 R \mathbf{v} - 3 R^2 \mathbf{v} + R^3 \mathbf{v}.
$$

Su respuesta modal es $F_3(\lambda) = 1 + (\tau_f \lambda)^3 / (1 - \tau_f \lambda)^3 = 1 - O((k h_{\text{avg}})^6)$ por paso. El error global acumulado a lo largo de $O(1/h)$ pasos es $O(h^5)$ en ondas físicas resueltas (por debajo del truncamiento espacial $O(h^2)$ y $O(h^4)$), mientras los modos de escala de malla se amortiguan a tasa $O(c/h)$. Como $I - \tau_f K$ tiene número de condición $O(1)$ independiente de $N$, en CPU iterativo y CUDA se resuelve en pocas iteraciones de BiCGSTAB con Jacobi sin armar una segunda jerarquía AMG.

Cuando se solicita simetría interior estricta en segundo orden (`spatial_order=2, symmetric=True`), `mGFD` simetriza los coeficientes positivos fuera de diagonal del bloque interior $G_{\Omega\Omega} = \max(0, K_{\Omega\Omega,\text{off}})$ y conserva íntegro el acoplamiento interior-frontera $K_{\Omega\Gamma}$:

$$
G_{\Omega\Omega,\text{sym}} = \frac{1}{2}(G_{\Omega\Omega} + G_{\Omega\Omega}^T), \qquad D_{ii} = -\sum_{j \ne i} G_{ij}, \qquad K_{\Omega\Omega} = K_{\Omega\Omega}^T \le 0.
$$

De este modo todos los valores propios interiores resultan reales y no positivos ($\operatorname{Im}(\lambda) \equiv 0$) sin activar `wave_filter`.
