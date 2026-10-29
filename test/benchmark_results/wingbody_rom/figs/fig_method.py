import sys; sys.path.insert(0, "/Users/prashanth/.claude/skills/svg-figs")
from svgfig import Figure

f = Figure("deck")

# measure common size
g = Figure("deck")
rows_size = ["TASOPT sizing iteration", "wing, tail, fuselage geometry", "$S$, $b$, $c_o$, $S_h$, $x_\\mathrm{wing}$"]
probe = g.node(0, 0, rows_size, 0)
W = probe.w + 40
H = max(g.node(0, 0, r, 0).h for r in [["a","b","c","$C_{MV_{f1}}$ $x_\\mathrm{wing}$"]]) + 30

X0 = (1920 - (3 * W + 300)) / 2
f.text(X0, 90, "Panel-updated factors inside TASOPT sizing", "title", "ink")
f.text(X0, 140, "One 3-D panel solve feeds cheap factors to every inner-loop call", "subtitle", "ink2")
siz = f.node(X0, 260, rows_size, 0, w=W, h=H)
pan = f.node(X0 + W + 150, 260, ["3-D panel solve", "fuselage source panels", "vortex lattice: wing, tail", "one LU, several right-hand sides"], 1, w=W, h=H)
fac = f.node(X0 + 2 * (W + 150), 260, ["Factors from the solution", "overspeed $f_{du}$ at root, break, tip", "lift carryover $f_{L_o}$, tip loss $f_{L_t}$", "$d\\epsilon/d\\alpha$, fuselage $C_{MV_{f1}}$"], 2, w=W, h=H)
f.arrow(siz.r, pan.l, "ink2")
f.arrow(pan.r, fac.l, "ink2")

rom = f.node(X0 + 2 * (W + 150), 640, ["Reduced-order model", "factors at the last solve", "plus first-order change", "with geometry"], 3, w=W, h=H)
inner = f.node(X0 + W + 150, 640, ["Inner-loop calls", "drag, trim, tail sizing", "about $10^3$ per sizing"], 0, w=W, h=H)
chk = f.node(X0, 640, ["Error indicator", "geometry moved past", "trust radius?"], 3, w=W, h=H)
f.arrow(fac.b, rom.t, "ink2")
f.arrow(rom.l, inner.r, "ink2")
f.arrow(inner.l, chk.r, "ink2")
f.connector([chk.t, (chk.t[0], siz.b[1])], "ink2")
f.text(chk.t[0] + 16, (chk.t[1] + siz.b[1]) / 2, "next sizing iteration", "label", "ink2")
f.text((siz.r[0] + pan.l[0]) / 2, siz.r[1] - 16, "only when the", "small", "emph", "middle")
f.text((siz.r[0] + pan.l[0]) / 2, siz.r[1] + 34, "indicator trips", "small", "emph", "middle")
f.save("fig_method.svg")
