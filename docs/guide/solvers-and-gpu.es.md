# Solvers y GPU

`mGFD` separa la física del problema (nube, fronteras y ecuación) del motor de álgebra lineal. El mismo script corre con factorización dispersa directa (`spsolve`), métodos iterativos de Krylov (`cg`, `bicgstab`, `gmres`), multimalla algebraica integrada (`NativeAMG`), `PyAMG` opcional o GPU NVIDIA CUDA con solo ajustar uno o dos argumentos en `Solver`.

## ¿Qué solver conviene elegir?

Sigue esta ruta rápida al configurar tu simulación:

```mermaid
flowchart TD
    Q1{"¿Cuántos nodos tiene tu nube?"} -->|"< 10,000 nodos"| S1["CPU spsolve (predeterminado)<br/>Rápido, exacto, sin configuración"]
    Q1 -->|">= 10,000 nodos"| Q2{"¿Tienes GPU NVIDIA<br/>con CuPy?"}
    Q2 -->|"Sí"| Q3{"¿Problema dominado por<br/>advección (D << 1)?"}
    Q3 -->|"No"| S2["device='cuda', linear_solver='amg'<br/>Más rápido en nubes grandes y transitorios largos"]
    Q3 -->|"Sí"| S3["CPU bicgstab + ilu<br/>(converge en pocas iteraciones)"]
    Q2 -->|"No (solo CPU)"| Q4{"¿Elíptico estacionario o<br/>advección dominante?"}
    Q4 -->|"Elíptico (Poisson / Neumann)"| S4["CPU linear_solver='amg'<br/>Menor memoria y más rápido que spsolve"]
    Q4 -->|"Advección dominante"| S3
    Q4 -->|"Transitorio corto o medio"| S1
```

### Recomendaciones por familia de EDP

| Tipo de EDP | Mejor ajuste en CPU | Mejor ajuste en GPU CUDA |
| :--- | :--- | :--- |
| Poisson estacionario / Neumann mixto | `linear_solver="amg"` | `device="cuda", linear_solver="amg"` |
| Calor / Advección-Difusión transitorio | `spsolve` ($N$ chico) o `amg` ($N$ grande) | `device="cuda", linear_solver="amg"` |
| Onda transitoria ($O(h^2)$ o $O(h^4)$) | `spsolve` (máxima precisión) o `amg` | `device="cuda", linear_solver="amg"` |
| Perturbación singular ($D \ll 1$) | `linear_solver="bicgstab", preconditioner="ilu"` | CPU `bicgstab` + `ilu` o `spsolve` |

## Cambiar entre CPU y GPU CUDA

Pasa `linear_solver`, `preconditioner`, `tol` y `device` directo al constructor de `Solver`:

=== "CPU directo (`spsolve`)"

    ```python
    from mGFD import Solver

    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="spsolve",
        device="cpu",
    )
    result = solver.solve()
    ```

=== "CPU `NativeAMG`"

    ```python
    from mGFD import Solver

    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="amg",
        amg_backend="auto",      # Usa PyAMG si está instalado, si no NativeAMG integrado
        tol=1e-10,
        device="cpu",
    )
    result = solver.solve()
    print(f"Solver: {result.linear_solver} | iteraciones: {result.iterations}")
    ```

=== "GPU NVIDIA CUDA (`NativeAMG`)"

    ```python
    from mGFD import Solver

    solver = Solver(
        domain,
        pde,
        spatial_order=4,
        linear_solver="amg",
        tol=1e-10,
        device="cuda",
    )
    result = solver.solve()
    ```

!!! tip "Precisión en corridas largas de ondas en GPU"
    Al avanzar miles de pasos con un solver iterativo, los pequeños residuos de cada paso pueden acumularse ligeramente. Si buscas precisión de solver directo en nubes muy grandes con muchos pasos de tiempo, ajusta una tolerancia más estricta (por ejemplo `tol=1e-11`).

## Evaluación libre de matriz (`compute_K_matvec`)

En nubes muy grandes donde guardar la matriz dispersa CSR completa excede la memoria RAM disponible, `compute_K_matvec` construye un operador compilado con Numba que evalúa $K \mathbf{x}$ al vuelo desde las coordenadas y los índices de vecinos:

```python
from scipy.sparse.linalg import LinearOperator, bicgstab
from mGFD.spatial import compute_K_matvec

matvec = compute_K_matvec(
    cloud.points,
    cloud.neighbors,
    L=[0, 0, 2, 0, 2, 0],
    spatial_order=4,
)
op = LinearOperator((len(cloud), len(cloud)), matvec=matvec)
u, info = bicgstab(op, rhs, rtol=1e-10)
```

??? note "Detalle técnico: cómo adapta `NativeAMG` su jerarquía según la EDP"
    `NativeAMG` (`mGFD.solvers.amg`) es un ciclo V de multimalla algebraica por agregación sin dependencias externas que corre en CPU con Numba y en VRAM con CUDA:
    1. **Eliminación exacta de Dirichlet y normalización de signo:** `LinearSystemSolver` elimina las filas identidad de Dirichlet antes de armar la jerarquía y normaliza el signo de cada fila interior ($D_s A x = D_s b$) para conservar diagonal positiva.
    2. **Selección automática SA-AMG frente a UA-AMG:** antes de agregar nodos, `NativeAMG` mide la asimetría escalada $\alpha_{\text{asym}} = \|D^{-1} A - (D^{-1} A)^T\|_F / \|D^{-1} A\|_F$. En operadores simétricos o moderadamente asimétricos ($\alpha_{\text{asym}} \le 0.50$) usa agregación suavizada (SA-AMG); en transporte upwind muy asimétrico ($\alpha_{\text{asym}} > 0.50$) cambia a agregación sin suavizado (UA-AMG).
    3. **Suavizadores dedicados y arranque en caliente:** en CPU aplica Gauss-Seidel simétrico compilado con Numba (con cambio automático a Gauss-Seidel simétrico paralelo por bloques en nubes grandes con alta localidad), acompañado de una factorización LU densa en Numba para el nivel más grueso y espacios de trabajo Krylov preasignados. En CUDA todo el ciclo V multinivel de Jacobi amortiguado se captura en un solo CUDA Graph con kernels nativos en CUDA C (`cp.RawModule`) residentes en VRAM. En problemas transitorios la jerarquía se construye una vez en $t = 0$ y cada paso parte de $\mathbf{u}^n$.

Siguiente paso: aprende a cargar nubes externas, exportar a ParaView y guardar animaciones en [Archivos y visualización](io-and-visualization.md).
