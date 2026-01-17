# piePower: Power Systems Analysis Tool - Load Flow Simulator

## Project Idea
**piePower** is a robust Command Line Interface (CLI) tool written in Python for performing **Load Flow Analysis** on electrical power systems. It uses the **Newton-Raphson (NR) method** to calculate the voltage magnitudes and phase angles at every bus in a network, given the system's bus and line data.

The project is built from scratch using core Python libraries like `NumPy` for linear algebra and `Pandas` for efficient data handling, demonstrating a deep understanding of the underlying power system mathematics.

## Core Algorithm: Newton-Raphson Method

The solver is implemented in `solver.py` and handles the three standard bus types:

1.  **Slack Bus (Swing):** Voltage magnitude ($V$) and phase angle ($\delta$) are known (usually $1.0 \angle 0^\circ$).
2.  **PQ Bus (Load):** Real ($P$) and Reactive ($Q$) power are known; $V$ and $\delta$ are unknown.
3.  **PV Bus (Generator):** $P$ and $V$ magnitude are known; $Q$ and $\delta$ are unknown.

The core steps of the algorithm are:
1.  **Y-Bus Matrix Construction:** Convert physical line impedances to a nodal admittance matrix ($Y_{bus}$).
2.  **Power Mismatch Calculation:** Calculate the difference between scheduled power and calculated power ($\Delta P$ and $\Delta Q$).
3.  **Jacobian Matrix Calculation:** Construct the Jacobian matrix ($J$), which maps small changes in $V$ and $\delta$ to changes in power flow.
4.  **Iteration:** Update $V$ and $\delta$ using the mismatch vector and the inverse Jacobian until the error is below a tolerance (e.g., $10^{-6}$).

## Expert-Level Features

To ensure the tool is "Expert Level," the solver includes checks for system stability:

*   **Voltage Collapse Detection:** The solver checks if the **Jacobian matrix becomes singular** during the iteration process. A singular Jacobian is a strong indicator of a potential voltage collapse, and the simulation will terminate with a warning.
*   **Low Voltage Warning:** The solver issues a warning if any bus voltage drops below **0.95 p.u.**, flagging potential instability.

## Repository Structure

| File Name | Description |
| :--- | :--- |
| `main.py` | The execution script and Command Line Interface (CLI). |
| `solver.py` | The core logic for $Y_{bus}$ construction and the Newton-Raphson iterations. |
| `bus_data.csv` | Input file containing bus parameters (ID, Type, P/Q load/gen, V initial). |
| `line_data.csv` | Input file containing line parameters (From Bus, To Bus, R, X). |
| `results.txt` | Output file showing final bus voltages, angles, and net power flows. |
| `README.md` | This documentation file. |

## Installation

The project requires Python 3 and the following libraries:

```bash
sudo pip3 install numpy pandas
```

## Usage

### 1. Prepare Input Data

Ensure your bus and line data are formatted correctly in `bus_data.csv` and `line_data.csv`.

**`bus_data.csv` Format:**
| Bus_ID | Type | P_load (MW) | Q_load (MVAR) | P_gen (MW) | Q_gen (MVAR) | V_init (p.u.) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | Slack | 0 | 0 | 0 | 0 | 1.0 |
| 2 | PQ | 400 | 250 | 0 | 0 | 1.0 |
| 3 | PV | 0 | 0 | 200 | 0 | 1.04 |

**`line_data.csv` Format:**
| From_Bus | To_Bus | R (p.u.) | X (p.u.) | B (p.u.) |
| :--- | :--- | :--- | :--- | :--- |

### 2. Run the Simulator

Execute the main script from the command line:

```bash
python3 main.py --bus bus_data.csv --line line_data.csv --base_mva 100
```

**Optional Arguments:**
*   `--bus`: Path to bus data file (default: `bus_data.csv`)
*   `--line`: Path to line data file (default: `line_data.csv`)
*   `--base_mva`: System base MVA (default: `100.0`)
*   `--tol`: Convergence tolerance (default: `1e-6`)
*   `--max_iter`: Maximum iterations (default: `50`)
*   `--output`: Output file name (default: `results.txt`)

### 3. Review Results

The results will be printed to the console and saved to `results.txt`.

**Example Output (from `results.txt`):**

```
--- piePower Load Flow Results ---
STATUS: Converged Successfully

 Bus  Type    V_mag   V_angle    P_net_MW  Q_net_MVAR
   1 Slack 1.000000  0.000000  223.024826 -106.538896
   2    PQ 0.950722 -3.560555 -399.999998 -249.999999
   3    PV 1.040000 -1.714714  200.000000  405.119954

--- End of Report ---
```

The output provides the final voltage magnitude ($V_{mag}$ in p.u.), phase angle ($V_{angle}$ in degrees), and the net real and reactive power injection at each bus (in MW/MVAR).
