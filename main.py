import pandas as pd
import argparse
import sys
from solver import PowerFlowSolver

def main():
    parser = argparse.ArgumentParser(description='piePower: Power Systems Analysis Tool - Load Flow Simulator')
    parser.add_argument('--bus', type=str, default='bus_data.csv', help='Path to bus data CSV')
    parser.add_argument('--line', type=str, default='line_data.csv', help='Path to line data CSV')
    parser.add_argument('--base_mva', type=float, default=100.0, help='Base MVA (default: 100)')
    parser.add_argument('--tol', type=float, default=1e-6, help='Convergence tolerance (default: 1e-6)')
    parser.add_argument('--max_iter', type=int, default=50, help='Max iterations (default: 50)')
    parser.add_argument('--output', type=str, default='results.txt', help='Output file for results')

    args = parser.parse_args()

    try:
        print(f"--- piePower Load Flow Simulator ---")
        print(f"Loading data from {args.bus} and {args.line}...")
        
        bus_df = pd.read_csv(args.bus)
        line_df = pd.read_csv(args.line)
        
        # Basic validation
        required_bus_cols = ['Bus_ID', 'Type', 'P_load', 'Q_load', 'P_gen', 'Q_gen', 'V_init']
        required_line_cols = ['From_Bus', 'To_Bus', 'R', 'X']
        
        # Fill NaN values with 0 for power columns
        for col in ['P_load', 'Q_load', 'P_gen', 'Q_gen']:
            if col in bus_df.columns:
                bus_df[col] = bus_df[col].fillna(0)

        for col in required_bus_cols:
            if col not in bus_df.columns:
                raise ValueError(f"Missing column in bus data: {col}")
        for col in required_line_cols:
            if col not in line_df.columns:
                raise ValueError(f"Missing column in line data: {col}")

        solver = PowerFlowSolver(
            bus_df, 
            line_df, 
            base_mva=args.base_mva, 
            tolerance=args.tol, 
            max_iterations=args.max_iter
        )
        
        print("Starting Newton-Raphson solver...")
        results, warning = solver.solve()
        
        if results is None:
            print(f"Error: {warning}")
            sys.exit(1)
            
        if warning:
            print(f"\n{warning}")

        # Display results
        print("\n--- Load Flow Results ---")
        print(results.to_string(index=False))
        
        # Save to file
        with open(args.output, 'w') as f:
            f.write("--- piePower Load Flow Results ---\n")
            if warning:
                f.write(f"STATUS: {warning}\n\n")
            else:
                f.write("STATUS: Converged Successfully\n\n")
            f.write(results.to_string(index=False))
            f.write("\n\n--- End of Report ---")
            
        print(f"\nResults saved to {args.output}")

    except FileNotFoundError as e:
        print(f"Error: File not found - {e.filename}")
        sys.exit(1)
    except Exception as e:
        print(f"An unexpected error occurred: {e}")
        sys.exit(1)

if __name__ == "__main__":
    main()
