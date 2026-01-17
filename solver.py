import numpy as np
import pandas as pd

class PowerFlowSolver:
    def __init__(self, bus_df, line_df, base_mva=100, tolerance=1e-6, max_iterations=50):
        self.bus_df = bus_df
        self.line_df = line_df
        self.base_mva = base_mva
        self.tolerance = tolerance
        self.max_iterations = max_iterations
        self.n_bus = len(bus_df)
        self.Y_bus = self._build_y_bus()
        
        # Initialize V and delta
        self.V = bus_df['V_init'].values.astype(float)
        self.delta = np.zeros(self.n_bus)
        
        # Identify bus types
        self.slack_idx = bus_df[bus_df['Type'] == 'Slack'].index[0]
        self.pv_indices = bus_df[bus_df['Type'] == 'PV'].index.tolist()
        self.pq_indices = bus_df[bus_df['Type'] == 'PQ'].index.tolist()
        
        # Scheduled P and Q (in p.u.)
        self.P_sched = (bus_df['P_gen'] - bus_df['P_load']).values / base_mva
        self.Q_sched = (bus_df['Q_gen'] - bus_df['Q_load']).values / base_mva

    def _build_y_bus(self):
        Y = np.zeros((self.n_bus, self.n_bus), dtype=complex)
        for _, line in self.line_df.iterrows():
            f = int(line['From_Bus']) - 1
            t = int(line['To_Bus']) - 1
            z = complex(line['R'], line['X'])
            y = 1 / z
            b_sh = complex(0, line.get('B', 0) / 2)
            
            Y[f, f] += y + b_sh
            Y[t, t] += y + b_sh
            Y[f, t] -= y
            Y[t, f] -= y
        return Y

    def calculate_mismatches(self):
        P_calc = np.zeros(self.n_bus)
        Q_calc = np.zeros(self.n_bus)
        
        V_complex = self.V * np.exp(1j * self.delta)
        
        for i in range(self.n_bus):
            sum_val = np.sum(self.Y_bus[i, :] * V_complex)
            S = V_complex[i] * np.conj(sum_val)
            P_calc[i] = S.real
            Q_calc[i] = S.imag
            
        dP = self.P_sched - P_calc
        dQ = self.Q_sched - Q_calc
        
        return dP, dQ

    def build_jacobian(self):
        delta_idx = [i for i in range(self.n_bus) if i != self.slack_idx]
        v_idx = self.pq_indices
        
        n_delta = len(delta_idx)
        n_v = len(v_idx)
        dim = n_delta + n_v
        J = np.zeros((dim, dim))
        
        V_complex = self.V * np.exp(1j * self.delta)
        
        P = np.zeros(self.n_bus)
        Q = np.zeros(self.n_bus)
        for i in range(self.n_bus):
            sum_val = np.sum(self.Y_bus[i, :] * V_complex)
            S = V_complex[i] * np.conj(sum_val)
            P[i] = S.real
            Q[i] = S.imag

        # J1: dP/ddelta
        for i_idx, i in enumerate(delta_idx):
            for j_idx, j in enumerate(delta_idx):
                if i == j:
                    J[i_idx, j_idx] = -Q[i] - (self.V[i]**2) * self.Y_bus[i, i].imag
                else:
                    Vi = self.V[i]
                    Vj = self.V[j]
                    theta_ij = np.angle(self.Y_bus[i, j])
                    delta_ij = self.delta[i] - self.delta[j]
                    J[i_idx, j_idx] = Vi * Vj * np.abs(self.Y_bus[i, j]) * np.sin(delta_ij - theta_ij)

        # J2: dP/dV
        for i_idx, i in enumerate(delta_idx):
            for j_idx, j in enumerate(v_idx):
                if i == j:
                    J[i_idx, n_delta + j_idx] = (P[i] / self.V[i]) + self.V[i] * self.Y_bus[i, i].real
                else:
                    Vi = self.V[i]
                    theta_ij = np.angle(self.Y_bus[i, j])
                    delta_ij = self.delta[i] - self.delta[j]
                    J[i_idx, n_delta + j_idx] = Vi * np.abs(self.Y_bus[i, j]) * np.cos(delta_ij - theta_ij)

        # J3: dQ/ddelta
        for i_idx, i in enumerate(v_idx):
            for j_idx, j in enumerate(delta_idx):
                if i == j:
                    J[n_delta + i_idx, j_idx] = P[i] - (self.V[i]**2) * self.Y_bus[i, i].real
                else:
                    Vi = self.V[i]
                    Vj = self.V[j]
                    theta_ij = np.angle(self.Y_bus[i, j])
                    delta_ij = self.delta[i] - self.delta[j]
                    J[n_delta + i_idx, j_idx] = -Vi * Vj * np.abs(self.Y_bus[i, j]) * np.cos(delta_ij - theta_ij)

        # J4: dQ/dV
        for i_idx, i in enumerate(v_idx):
            for j_idx, j in enumerate(v_idx):
                if i == j:
                    J[n_delta + i_idx, n_delta + j_idx] = (Q[i] / self.V[i]) - self.V[i] * self.Y_bus[i, i].imag
                else:
                    Vi = self.V[i]
                    theta_ij = np.angle(self.Y_bus[i, j])
                    delta_ij = self.delta[i] - self.delta[j]
                    J[n_delta + i_idx, n_delta + j_idx] = Vi * np.abs(self.Y_bus[i, j]) * np.sin(delta_ij - theta_ij)

        return J, delta_idx, v_idx

    def solve(self):
        converged = False
        warning = None
        for iteration in range(self.max_iterations):
            dP, dQ = self.calculate_mismatches()
            
            mismatch = np.concatenate([dP[[i for i in range(self.n_bus) if i != self.slack_idx]], dQ[self.pq_indices]])
            if np.max(np.abs(mismatch)) < self.tolerance:
                converged = True
                break
            
            J, delta_idx, v_idx = self.build_jacobian()
            
            if np.abs(np.linalg.det(J)) < 1e-12:
                return None, f"Voltage Collapse Warning: Jacobian is singular at iteration {iteration}."
            
            dx = np.linalg.solve(J, mismatch)
            
            n_delta = len(delta_idx)
            self.delta[delta_idx] += dx[:n_delta]
            self.V[v_idx] += dx[n_delta:]
            
            if np.any(self.V < 0.95):
                warning = "Warning: Low voltage detected (< 0.95 p.u.). Potential instability."

        if not converged:
            return None, "Solver did not converge within the maximum number of iterations."
        
        return self._prepare_results(), warning

    def _prepare_results(self):
        V_complex = self.V * np.exp(1j * self.delta)
        P_final = np.zeros(self.n_bus)
        Q_final = np.zeros(self.n_bus)
        for i in range(self.n_bus):
            sum_val = np.sum(self.Y_bus[i, :] * V_complex)
            S = V_complex[i] * np.conj(sum_val)
            P_final[i] = S.real * self.base_mva
            Q_final[i] = S.imag * self.base_mva
            
        results = []
        for i in range(self.n_bus):
            results.append({
                'Bus': i + 1,
                'Type': self.bus_df.iloc[i]['Type'],
                'V_mag': self.V[i],
                'V_angle': np.degrees(self.delta[i]),
                'P_net_MW': P_final[i],
                'Q_net_MVAR': Q_final[i]
            })
        return pd.DataFrame(results)
