from folding.energy import classify
from ui.colors import CLASS_COLORS, CLASS_NAMES

def residue_classes(sequence, residue_props):
    """HPQ class letter for every residue of the sequence."""
    return [
        classify(residue_props[aa]["hydrophobicity"], residue_props[aa]["charge"])
        for aa in sequence
    ]

def sequence_html(sequence, residue_props):
    """HTML strip of the sequence: one coloured box per residue (by HPQ class), numbered from the N-terminus."""
    if not sequence:
        return ""
    classes = residue_classes(sequence, residue_props)

    boxes = []
    for i, (aa, cls) in enumerate(zip(sequence, classes)):
        boxes.append(
            '<div style="text-align:center;margin:2px;">'
            f'<div style="background:{CLASS_COLORS[cls]};color:#000;font-family:monospace;'
            f'font-weight:bold;padding:2px 7px;border-radius:4px;">{aa}</div>'
            f'<div style="font-size:0.65rem;color:#888;">{i + 1}</div>'
            '</div>'
        )

    end_style = "font-weight:bold;color:#d62728;margin:2px 6px;padding-top:2px;"
    legend = "".join(
        f'<span style="margin-right:14px;"><span style="background:{CLASS_COLORS[c]};'
        f'border-radius:3px;padding:0 8px;margin-right:4px;">&nbsp;</span>{CLASS_NAMES[c]}</span>'
        for c in ("H", "P", "Q")
    )
    return (
        '<div style="display:flex;flex-wrap:wrap;align-items:flex-start;">'
        f'<span style="{end_style}">N</span>{"".join(boxes)}<span style="{end_style}">C</span>'
        '</div>'
        f'<div style="font-size:0.8rem;color:#888;margin-top:4px;">{legend}</div>'
    )