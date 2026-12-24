# 685 task j: predictions and reading, fixed before the cross form was computed (E)
Question (B 8039026619): is the term linear in S_t in lemma (K-c) (187 5.1 table row 3) effective?
Model: curve only; K* rows of note 186; q = tangential node values, E[q] = its normal part (proof step 4); f = node values of nu^h. Script 685_row3.py.
Seen before this fix: the tool rows and the q = 0 quadratic form only (circle saturates, a = 1 on the circle gives 0, half-shift-less control blows up). No cross form and no time run was computed.
Readings (slope of the quantity vs h, i.e. quantity ~ h^slope):
- static: sup |C(f,q)| / (|d_s f| |d_s q|), pairs N 128->256 and 256->384, for circle cos/mix and ellipse one/cos/mix (circle one excluded: exact antisymmetry).
- dynamic: max_t |d_s nu_total| / S_t, pairs 64->128 and 128->256 (residual q added every step, tau = 0.45 H^2, T = 1; coherent worst direction and random directions).
- both pairs <= 0.25: "row 3 is effective at this level (the bound is sharp)". both >= 0.75: "in this model the linear coefficient shrinks like h (bound is loose in this direction)". otherwise: unreadable.
- Not finding an effect is NOT written as "the sharper condition holds": no surface tension, no flow, no force, smooth a only.
Predictions: static slope about 1 (6 in 10). dynamic slope >= 0.75 (7 in 10).
