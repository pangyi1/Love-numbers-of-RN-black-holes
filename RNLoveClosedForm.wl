(* RN_Love_RW_Harrison.pdf: Eqs. (4.11), (6.19), and (6.24).
   x = q/mu. The output order is {kS, kZ}, or {RS, RZ} at half-integer h. *)
rnClosedLove[d_Integer, l_Integer, x_?NumericQ] /;
    d >= 4 && l >= 2 && TrueQ[Abs[x] <= 1] := Module[
  {h = l/(d - 3), g = (l + d - 2)/(l - 1), delta, n, seed, scale},
  If[IntegerQ[h], Return[{0, 0}]];
  n = 2 h + 1;
  If[Abs[x] == 1 && h < 1/2, Return[{Infinity, Infinity}]];
  delta = Sqrt[(1 - x) (1 + x)];
  seed = Exp[4 LogGamma[h + 1] - 2 LogGamma[n + 1]] n *
    If[IntegerQ[2 h], -1/Pi^2, Tan[Pi h]/(2 Pi)];
  (* Combine (1-sigma)^n with 1/(1-x^2) before evaluation. *)
  scale = ((h + 1)/h)^2 (2/(1 + delta))^n If[n == 2, 1, delta^(n - 2)] seed;
  scale {1 + g x^2, g (g + x^2)}
];

rnClosedData[d : (5 | 10), charges_: Automatic] := Module[
  {ls = If[d == 5, {3, 5, 7}, {2, 3, 4}], qs},
  qs = If[charges === Automatic, N[Range[If[d == 5, 100, 99]]/100], charges];
  AssociationThread[ls, Table[
    Prepend[N[rnClosedLove[d, l, #]], #] & /@ qs, {l, ls}]]
];


