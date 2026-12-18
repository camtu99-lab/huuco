"""Kiểm thử bộ đổi đồ thị vẽ tay -> SMILES. Chạy: python tests/test_draw.py"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from rdkit import Chem
from formula_input import drawing_to_smiles


def G(atoms, bonds):
    return {"atoms": [dict(id=i + 1, **(a if isinstance(a, dict) else {"el": a})) for i, a in enumerate(atoms)],
            "bonds": [{"a": a, "b": b, "o": o} for a, b, o in bonds]}


def canon(s):
    return Chem.MolToSmiles(Chem.MolFromSmiles(s))


OK = {
    "ethanol": (G(["C", "C", "O"], [(1, 2, 1), (2, 3, 1)]), "CCO"),
    "acetylene": (G(["C", "C"], [(1, 2, 3)]), "C#C"),
    "benzene": (G(["C"] * 6, [(1, 2, 2), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 2), (6, 1, 1)]), "c1ccccc1"),
    "explicit H": (G(["C", "H", "H", "H", "H"], [(1, 2, 1), (1, 3, 1), (1, 4, 1), (1, 5, 1)]), "C"),
    "nitromethane": (G(["C", {"el": "N", "chg": 1, "h": 0}, "O", {"el": "O", "chg": -1}], [(1, 2, 1), (2, 3, 2), (2, 4, 1)]), "C[N+](=O)[O-]"),
    "methyl acetate": (G(["C", "C", "O", {"el": "O", "h": 0}, "C"], [(1, 2, 1), (2, 3, 2), (2, 4, 1), (4, 5, 1)]), "COC(C)=O"),
}
for name, (g, want) in OK.items():
    smi, err = drawing_to_smiles(g)
    assert err is None and smi and canon(smi) == canon(want), (name, smi, err)

# lỗi hóa trị: vẫn trả SMILES để luồng parse_student báo lỗi và khoanh đỏ
smi, err = drawing_to_smiles(G(["C"] * 6, [(1, k, 1) for k in range(2, 7)]))
assert err is None and smi and Chem.MolFromSmiles(smi) is None

# các trường hợp không phân tích được
assert drawing_to_smiles({"atoms": [], "bonds": []})[1]
assert drawing_to_smiles(G(["C", "C"], []))[1]                                   # hai phần rời
assert drawing_to_smiles(G(["C", "C", {"el": "O", "h": 0}], [(1, 2, 1), (2, 3, 1)]))[1]   # đầu nối bỏ ngỏ
assert drawing_to_smiles(G(["Xx"], []))[1]
print("OK test_draw")
