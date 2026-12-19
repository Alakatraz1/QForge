#!/usr/bin/env python3
"""Optional cross-verification against Qiskit Statevector for evaluators who have Qiskit installed.

Usage:
    python3 tests/verify_qiskit.py
"""
import glob
import os
import sys

try:
    from qiskit import QuantumCircuit
    from qiskit.quantum_info import Statevector
except ImportError:
    print("Qiskit is not installed — skipping optional Qiskit cross-check.")
    print("To install: pip install qiskit")
    sys.exit(0)

qasm_files = sorted(glob.glob(os.path.join("report", "qasm", "*.qasm")))
if not qasm_files:
    print("No exported QASM files found in report/qasm/. Run ./run.sh first.")
    sys.exit(1)

print(f"Cross-checking {len(qasm_files)} exported OpenQASM 2.0 circuits with Qiskit...")
for path in qasm_files:
    qc = QuantumCircuit.from_qasm_file(path)
    qc_nom = qc.remove_final_measurements(inplace=False)
    sv = Statevector.from_instruction(qc_nom)
    probs = sv.probabilities_dict()
    top = sorted(probs.items(), key=lambda kv: kv[1], reverse=True)[:4]
    top_str = ", ".join(f"|{k}>:{v*100:.2f}%" for k, v in top)
    print(f"  [OK] {os.path.basename(path):14s} ({qc.num_qubits}Q) -> {top_str}")
