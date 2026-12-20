# realness_check.py output

## c = 3 (L^- = (Z, 8c^2xy), |L'/L| = 72), pairs (h,h') = [(1, 12), (1, 0), (7, 36), (5, 24)], |C| <= 12

(a) max |S(-C) - conj S(C)| = 5.64e-18;   max |S(-C) - S(C)| = 1.5  (so S(-C) != S(C) for basis pairs)
(b) max |S_(-h,h')(C) + conj S_(h,h')(C)| = 2.52e-18
(c) odd vector e_h - e_(-h): max |Im S| = 2.39e-18;  max |S(-C) - S(C)| = 1.13e-17

## c = 5 (L^- = (Z, 8c^2xy), |L'/L| = 200), pairs (h,h') = [(1, 20), (3, 0), (11, 60), (5, 40)], |C| <= 12

(a) max |S(-C) - conj S(C)| = 1.22e-17;   max |S(-C) - S(C)| = 0.9  (so S(-C) != S(C) for basis pairs)
(b) max |S_(-h,h')(C) + conj S_(h,h')(C)| = 5.95e-18
(c) odd vector e_h - e_(-h): max |Im S| = 4.61e-18;  max |S(-C) - S(C)| = 1.47e-17

## (d) actual vectors of (3.1), c = 3

iota(e_s) for the 8 O/O' slots is odd: max |v_h + v_(-h)| = 0.0
S_(v,w)(-C) = S_(v,w)(C) for v = T-eigencomponents of conj(iota e_s), w = conj(w_0): 112 cases, max difference 2.78e-19

Run time: 2 s
