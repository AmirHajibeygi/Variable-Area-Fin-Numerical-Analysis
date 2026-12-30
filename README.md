# Numerical Thermal Analysis of a Variable-Area Fin

**HEAT TRANSFER · NUMERICAL MODELING**  
[Research portfolio](https://github.com/AmirHajibeygi) · [All projects](https://github.com/AmirHajibeygi?tab=repositories)

---

<div align="center">

<img src="figures/temperature-view.png" alt="Visualization of the calculated axial temperature profile; not a 3D conduction solution." width="680">

<sub>Visualization of the calculated axial temperature profile; not a 3D conduction solution.</sub>

</div>

## Project at a glance

| | |
| --- | --- |
| **Problem** | How can the temperature profile and heat flux of a variable-area fin be evaluated numerically? |
| **Method** | Use Bessel-series reference functions, polynomial root finding and cubic spline interpolation. |
| **Result and scope** | The example compares computed quantities against the implemented reference; independent validation and convergence checks remain necessary. |

**Contents:** [Project overview](#project-overview) · [Physical problem](#physical-problem) · [Numerical methods](#numerical-methods) · [Results and interpretation](#results-and-interpretation) · [Application workflow](#application-workflow) · [Files and requirements](#files-and-requirements) · [Scope and limitations](#scope-and-limitations)

**Related projects:** [2D fin study](https://github.com/AmirHajibeygi/Fin-Heat-Transfer-2D) · [3D fin study](https://github.com/AmirHajibeygi/Fin-Heat-Transfer-3D)

---

> **Python setup:** Install the project dependencies with `python -m pip install -r requirements.txt`. Versions are unpinned; see the setup and limitations below for external software and configuration.

## Project overview

This project uses numerical methods to analyze heat transfer along a fin whose cross-section varies with position. A Python application evaluates a Bessel-function-based reference temperature profile, finds positions corresponding to target temperatures, interpolates the resulting samples, and calculates heat flux from the temperature gradient. A Flask interface provides input controls, tables, accuracy summaries, and an interactive three-dimensional view.

The project is organized around a connected numerical workflow:

1. Specify the fin geometry and thermal parameters.
2. Select target temperatures and find their positions along the fin.
3. Construct a temperature-versus-position table and interpolate it with a cubic spline.
4. Differentiate the temperature spline to estimate heat flux, then interpolate the resulting flux values.
5. Compare each numerical result with the implemented reference functions.

The figures below are selected from the supplied project report. The repository contains the program and explanation; the raw report is not included.

## Physical problem

The fin extends from a base at `x = 0` to a tip at `x = L`. Heat is conducted along the fin and exchanged with a surrounding fluid. The supplied report describes a power-law profile for the fin height:

```text
H(x) = α (L − x)^(1/n)
```

![Variable-area fin geometry](figures/fin-geometry.png)

The analytical temperature formulation used by the report and Python functions corresponds to its selected `n = 1` case. For that case the code evaluates

```text
T(x) = T∞ + A I₀[C(L − x)]
q(x) = k C A I₁[C(L − x)]
```

where `I₀` and `I₁` are modified Bessel functions of the first kind, `T∞` is ambient temperature, `k` is thermal conductivity, and `q` is the axial heat flux derived from Fourier's law. The program computes

```text
b = αL / 2
C = √(2h / (bk))
A = (Tb − T∞) / I₀(CL)
```

using convection coefficient `h` and base temperature `Tb`. The Bessel functions are evaluated using finite series implemented in the program, so the reference values are themselves numerical approximations to the analytical expressions.

### Example parameters

The report illustrates one sample using `L = 0.11 m`, `α = 0.65`, `Tb = 85 °C`, `T∞ = 25 °C`, `h = 25 W/(m²·K)`, and `k = 205 W/(m·K)`. Its reported base and tip temperatures are approximately 85.00 °C and 83.78 °C, respectively. These are sample settings, not the application's startup defaults; the interface allows the user to enter different parameters.

![Fin temperature visualization](figures/temperature-view.png)

*The report's interactive view colors the displayed geometry according to the calculated axial temperature profile. It is a visualization of the model, not an independently solved three-dimensional conduction field. The interface geometry uses its own shape setting, so its displayed profile should not be assumed to reproduce every assumption in the one-dimensional thermal derivation.*

## Numerical methods

### 1. Target-temperature positions

For each target between the modeled tip and base temperatures, the program constructs a polynomial approximation to the `I₀` series after substituting `C(L − x)`. It solves the resulting polynomial, checks candidate roots, and retains a nearly real root in the physical interval `0 ≤ x ≤ L` with a sufficiently small polynomial residual.

The report describes a Bairstow-based polynomial root-finding procedure. The supplied `find_roots` implementation also contains scaling and additional numerical root-handling steps; inspect that function when studying its exact behavior. Polynomial truncation, root selection, and conditioning can affect results, especially at higher series orders.

![Target temperatures and calculated positions](figures/target-locations.png)

*Sample target temperatures and positions from the project interface. The displayed errors correspond to this particular run and reference calculation.*

### 2. Temperature interpolation

The valid temperature–position pairs are sorted and used to construct a natural cubic spline. Each interval has a cubic polynomial, and the coefficients are calculated from continuity conditions and endpoint constraints. The spline provides a continuous interpolated temperature at positions between the tabulated points.

The program removes duplicate positions and requires strictly increasing spline nodes. If too few valid target roots are found, it substitutes points from the calculated reference profile; the interface flags this fallback. Consequently, a successful plot does not necessarily mean every requested target temperature produced a root.

### 3. Heat-flux estimation

The code differentiates the cubic temperature spline and applies Fourier's law:

```text
q(x) = −k dT/dx
```

It compares the resulting flux values with the `I₁`-based reference expression. A second spline is constructed from flux values to estimate flux at additional positions.

![Numerical and reference heat flux](figures/heat-flux.png)

*Sample flux results from the report. Differentiation can amplify interpolation error, and relative error may become misleading when the reference flux is close to zero.*

## Results and interpretation

For its illustrated sample, the report lists mean absolute and relative errors for target-temperature recovery, temperature interpolation, numerical heat-flux estimation, and heat-flux interpolation. The target-temperature residuals in the shown table are very small, while the numerical heat-flux table has visibly larger relative errors at some positions. The reported values apply to the selected parameters and randomly generated sample points; they are not a guarantee of accuracy for other geometries or series lengths.

The reference temperature and flux functions are based on the same Bessel-series formulation used to construct the root polynomial. These comparisons are useful consistency checks, but they are not an independent experimental validation. Additional checks can compare the series to a trusted Bessel-function library, repeat the analysis for several sampling densities and seeds, and test convergence with series length.

## Application workflow

1. Run the Python application and open the local page.
2. Enter fin length, geometry coefficient, base and ambient temperatures, convection coefficient, conductivity, number of Bessel-series terms, and number of target points.
3. Select **Apply** and wait for the calculation to complete.
4. Inspect the 3D view, calculated constants, target-location table, interpolation tables, heat-flux comparison, and error summaries.
5. Check whether the interface reports fallback spline points before interpreting the root-finding results.

The target temperatures and test positions are randomly selected, so tables and aggregate errors can vary between runs.

## Files and requirements

| Path | Description |
| --- | --- |
| `Final HW1.py` | Bessel-series functions, polynomial root finding, spline interpolation, heat-flux calculations, and Flask interface. |
| `figures/` | Selected geometry, interface, and result figures from the project. |
| `README.md` | Project explanation and usage. |

The Python code imports Flask and Python standard-library modules. To run it locally:

```bash
python -m pip install flask
python "Final HW1.py"
```

Open `http://127.0.0.1:8000`. The program uses Flask's development server in debug mode; keep it on the local machine and disable debug mode before any deployment. The supplied Python file passed a syntax check, but its web interface and numerical results were not independently executed during repository preparation because Flask was unavailable in the environment.

## Scope and limitations

- The thermal reference is the selected one-dimensional fin formulation; the 3D view is not a separate 3D heat-transfer solver.
- Root-finding outcomes can depend on polynomial degree, coefficients, and tolerances. Inspect unsuccessful targets and fallback status.
- Spline and flux accuracy depend on the distribution and number of valid points; near-zero flux values require careful interpretation of relative error.
- Calculations compare against finite-series implementations of the analytical expressions, and the reported sample has not been independently reproduced here.

**Authors:** Amir Hajibeygi and Mobin Vandalvand, Department of Chemical and Petroleum Engineering, Sharif University of Technology.
