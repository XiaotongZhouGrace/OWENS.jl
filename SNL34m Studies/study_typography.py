"""Shared typography for SNL34m figures, including mathematical labels."""
from matplotlib import font_manager, rcParams

def apply_typography():
    name = "Times New Roman"
    font_manager.findfont(name, fallback_to_default=False)
    rcParams.update({
        "font.family": name, "font.serif": [name], "font.sans-serif": [name],
        "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "custom",
        "mathtext.rm": name, "mathtext.it": name + ":italic",
        "mathtext.bf": name + ":bold", "mathtext.bfit": name + ":bold:italic",
        "mathtext.sf": name, "mathtext.tt": name, "mathtext.cal": name,
        "mathtext.fallback": None,
    })
