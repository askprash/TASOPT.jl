import sys; sys.path.insert(0, "/Users/prashanth/.claude/skills/svg-figs")
from svgfig import Figure

f = Figure("deck")
g = Figure("deck")
probe = [g.node(0, 0, r, 0) for r in (
    ["Sizing iteration $k$", "geometry vector $g_k$", "(dimensionless shape, $M$, $C_L$)"],
    ["Settled and outside radius?", "$|g_k-g_{k-1}|_\\infty < r/5$", "and $|g_k-g_0|_\\infty > r$"],
)]
W = max(p.w for p in probe) + 30
H = max(p.h for p in probe) + 70
gap = 130
X0 = (1920 - (3 * W + 2 * gap)) / 2
f.text(X0, 90, "Trust-region update of the wing-body factors", "title", "ink")
f.text(X0, 140, "Runs at every sizing iteration; panel solves only on settled iterates", "subtitle", "ink2")

it = f.node(X0, 230, ["Sizing iteration $k$", "geometry vector $g_k$", "(dimensionless shape, $M$, $C_L$)"], 0, w=W, h=H)
dec = f.node(X0 + W + gap, 230, ["Settled and outside radius?", "$|g_k-g_{k-1}|_\\infty < r/5$", "and $|g_k-g_0|_\\infty > r$"], 1, w=W, h=H)
pred = f.node(X0 + 2 * (W + gap), 230, ["No: predict", "$F = F_0 + J\\,(g_k - g_0)$", "cost about 1 microsecond"], 3, w=W, h=H)
sol = f.node(X0 + W + gap, 560, ["Yes: panel solve", "$F$ at $g_k$, about 1.5 s", "error $e = \\sum_i w_i |F_i - F_{\\mathrm{pred},i}|$"], 2, w=W, h=H)
upd = f.node(X0 + 2 * (W + gap), 560, ["Update the model", "Broyden step on $J$", "$e>\\epsilon$: halve $r$;  $e<\\epsilon/4$: double $r$", "re-anchor $g_0, F_0$"], 3, w=W, h=H)
app = f.node(X0, 560, ["Apply $F$ to the aircraft", "overspeed, carryover, rolloff", "downwash, fuselage moment"], 0, w=W, h=H)

f.arrow(it.r, dec.l, "ink2")
f.arrow(dec.r, pred.l, "ink2")
f.arrow(dec.b, sol.t, "ink2")
f.arrow(sol.r, upd.l, "ink2")
f.connector([pred.b, (pred.b[0], pred.b[1] + 40), (app.t[0] + W / 4, pred.b[1] + 40), (app.t[0] + W / 4, app.t[1])], "ink2")
f.connector([upd.b, (upd.b[0], upd.b[1] + 50), (app.b[0], upd.b[1] + 50), app.b], "ink2")
f.arrow(app.t, it.b, "ink2")
f.text(X0, 900, "Weights $w_i = |\\partial\\,\\mathrm{PFEI}/\\partial F_i|/\\mathrm{PFEI}$, so $e$ reads as a PFEI fraction; tolerance $\\epsilon = 2\\times10^{-4}$.", "label", "ink2")
f.save("fig_rom.svg")
