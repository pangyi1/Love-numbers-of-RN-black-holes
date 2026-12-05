(* Independent numerical solver using the master equations from D5.nb and D10.nb. *)
rnNumericalDirectory = DirectoryName[$InputFileName];

(* Taylor coefficients of P and Q in t^2 y'' + t P y' + Q y == 0. *)
rnTaylorPair[{a_, b_, c_}, z_, center_, order_] := Module[{t, shifted},
  shifted = {a, b, c} /. z -> center + t;
  Table[PadRight[CoefficientList[Normal[Series[f, {t, 0, order}]], t], order + 1],
    {f, {t shifted[[2]]/shifted[[1]], t^2 shifted[[3]]/shifted[[1]]}}]
];

(* y = t^s Sum[v_j t^j]; skip the resonant order for the D5 source branch. *)
rnFrobenius[{p_, q_}, s_, order_] := Module[{v, numerator, indicial},
  v = ConstantArray[0, order + 1];
  v[[1]] = 1;
  numerator[j_Integer] := Total[Table[((s + j - i) p[[i + 1]] + q[[i + 1]]) v[[j - i + 1]],
    {i, 1, j}]];
  indicial[r_] := r (r - 1) + First[p] r + First[q];
  Do[v[[j + 1]] = -numerator[j]/indicial[s + j], {j, 1, order}];
  {v, If[Length[p] > order + 1, numerator[order + 1], 0]}
];

rnNumericalMode[5, ode_, z_, h_, precision_] := Module[{pq, n = 2 h + 1, obstruction},
  pq = rnTaylorPair[ode, z, 0, n];
  obstruction = Last[rnFrobenius[pq, -h, n - 1]];
  -obstruction/(2 (h + 1) - 1 + pq[[1, 1]])
];

rnNumericalMode[10, ode_, z_, h_, precision_] := Module[
  {order = 12, start = 1 - 10^-4, points = {1/1000, 1/200},
   atHorizon, atInfinity, horizon, source, response, u, sol, amplitudes, a, b, c},
  {a, b, c} = ode;
  atHorizon = rnTaylorPair[ode, z, 1, order];
  atInfinity = rnTaylorPair[ode, z, 0, order];
  horizon = First[rnFrobenius[atHorizon, 0, order]] . Table[(z - 1)^j, {j, 0, order}];
  source = z^-h (First[rnFrobenius[atInfinity, -h, order]] . Table[z^j, {j, 0, order}]);
  response = z^(h + 1) (First[rnFrobenius[atInfinity, h + 1, order]] . Table[z^j, {j, 0, order}]);
  sol = NDSolveValue[
    {u''[z] + (b/a) u'[z] + (c/a) u[z] == 0,
     u[start] == (horizon /. z -> start), u'[start] == (D[horizon, z] /. z -> start)},
    u, {z, First[points], start}, WorkingPrecision -> precision,
    AccuracyGoal -> Floor[precision/2], PrecisionGoal -> Floor[precision/2]];
  If[Head[sol] =!= InterpolatingFunction, Return[$Failed]];
  amplitudes = LinearSolve[({response, source} /. z -> #) & /@ points, sol /@ points];
  (* The horizon normalization cancels in the response-to-source ratio. *)
  If[MatchQ[amplitudes, {_?NumberQ, _?NumberQ}] && amplitudes[[2]] != 0,
    amplitudes[[1]]/amplitudes[[2]], $Failed]
];

rnNumericalLove::mode = "Numerical solve failed for D=`1`, l=`2`, q/mu=`3`, mode=`4`.";

rnD5NumericalMaxCharge = 99/100;
rnNumericalModes[5] = {3, 5, 7};
rnNumericalModes[10] = {2, 3, 4};

rnNumericalLove[d : (5 | 10), l_Integer, x_?NumericQ, precision_Integer : 32] /;
    MemberQ[rnNumericalModes[d], l] && 0 <= x <= 1 && (d == 5 || x < 1) := Module[
  {z, u, a2, a1, a0, linearODE, h = l/(d - 3), q, m = (l - 1) (d + l - 2), c, modes},
  q = If[x == 1, 1, N[If[MachineNumberQ[x], Rationalize[x, 10^-15], x], precision + 24]];
  c = -2 m q/(d - 1 + Sqrt[(d - 1)^2 + 4 m q^2]);
  modes = Table[
    linearODE = rnEquation[d, l, sign, q, z, u] /.
      {u''[z] -> a2, u'[z] -> a1, u[z] -> a0};
    With[{value = N[rnNumericalMode[d, D[linearODE, #] & /@ {a2, a1, a0},
        z, h, precision], precision]},
      If[!NumberQ[value],
        Message[rnNumericalLove::mode, d, l, x, sign];
        Return[$Failed]];
      value],
    {sign, {-1, 1}}];
  {{c^2, m}, {m, c^2}} . modes/(c^2 + m)
];

rnNumericalData[d : (5 | 10), charges_: Automatic, parallel_: True] := Module[
  {qs, ls = rnNumericalModes[d], jobs, work, values},
  qs = If[charges === Automatic, Range[If[d == 5, 100 rnD5NumericalMaxCharge, 99]]/100, charges];
  If[qs === {}, Return[AssociationThread[ls, ConstantArray[{}, Length[ls]]]]];
  jobs = Tuples[{ls, qs}];
  work[{l_, q_}] := With[{value = rnNumericalLove[d, l, q]},
    If[VectorQ[value, NumberQ], Prepend[value, q], $Failed]];
  values = If[TrueQ[parallel] && Length[qs] > 1,
    DistributeDefinitions[work, rnNumericalLove, rnNumericalModes, rnNumericalMode,
      rnEquation, rnTaylorPair, rnFrobenius];
    ParallelMap[work, jobs],
    work /@ jobs];
  If[TrueQ[parallel] && Length[qs] > 1,
    values = MapThread[If[MatchQ[#1, {_?NumberQ, _?NumberQ, _?NumberQ}], #1, work[#2]] &,
      {values, jobs}]];
  If[MemberQ[values, $Failed], Return[$Failed]];
  AssociationThread[ls, Partition[values, Length[qs]]]
];

(* Compare against the points embedded in the two saved plot outputs.
   Clipped line intersections need not be on the original charge grid. *)
rnNumericalReference[d : (5 | 10)] := Module[{notebook, lines},
  notebook = Get[FileNameJoin[{rnNumericalDirectory, "D" <> ToString[d] <> ".nb"}]];
  lines = Cases[notebook, LineBox[CompressedData[s_String]] :> Uncompress[s], Infinity];
  If[Length[lines] == 6 && AllTrue[lines, MatrixQ[#, NumberQ] &], lines, $Failed]
];

rnNumericalCompare[d : (5 | 10), data_Association] := Module[
  {lines = rnNumericalReference[d], ls = rnNumericalModes[d], matched},
  If[lines === $Failed, Return[$Failed]];
  Table[
    matched = Association[(Round[100 First[#]] -> #[[i + 1]]) & /@
      Select[data[ls[[j]]], Abs[100 First[#] - Round[100 First[#]]] < 10^-9 &]];
    With[{pairs = Cases[lines[[3 (i - 1) + j]],
      {x_, y_} /; Abs[100 x - Round[100 x]] < 10^-9 && KeyExistsQ[matched, Round[100 x]] :>
        {matched[Round[100 x]], y}]},
      <|"L" -> ls[[j]], "Channel" -> {"S", "Z"}[[i]], "Points" -> Length[pairs],
        "MaxAbsoluteDifference" -> If[pairs === {}, Missing["NoOverlap"],
          Max[Abs[Subtract @@ #] & /@ pairs]]|>],
    {i, 2}, {j, 3}] // Flatten
];

(* Master equations extracted from D5.nb and D10.nb, with mu = 1. *)
rnEquation[5, 3, -1, q_, z_, u_] :=
  -((1)/(1+3 (q)^(2)+Sqrt[1+3 (q)^(2)]))(153 (q)^(6) ((1+Sqrt[1-(q)^(2)]))^(2) (z)^(4)+3 (q)^(4) ((1+Sqrt[1-(q)^(2)]))^(2) (z)^(2) (200 ((1+Sqrt[1-(q)^(2)]))^(2)-56 (1+Sqrt[1-(q)^(2)]) (3+Sqrt[1+3 (q)^(2)]) z+(17+Sqrt[1+3 (q)^(2)]) (z)^(2))+48 (1+Sqrt[1-(q)^(2)]) (1+Sqrt[1+3 (q)^(2)]) ((q)^(4) (5 (5+Sqrt[1-(q)^(2)])-2 z)+4 (1+Sqrt[1-(q)^(2)]) (20-4 z+(z)^(2))-(q)^(2) (20 (5+3 Sqrt[1-(q)^(2)])-8 (2+Sqrt[1-(q)^(2)]) z+(3+Sqrt[1-(q)^(2)]) (z)^(2)))-8 (q)^(2) (90 (q)^(6)+(q)^(4) (-540 (3+Sqrt[1-(q)^(2)])+12 (5+Sqrt[1-(q)^(2)]) (3+7 Sqrt[1+3 (q)^(2)]) z-(43+37 Sqrt[1+3 (q)^(2)]) (z)^(2))-4 (1+Sqrt[1-(q)^(2)]) (720-48 (3+7 Sqrt[1+3 (q)^(2)]) z+(86+74 Sqrt[1+3 (q)^(2)]) (z)^(2)+3 (-7+Sqrt[1+3 (q)^(2)]) (z)^(3))+(q)^(2) (1440 (3+2 Sqrt[1-(q)^(2)])-48 (5+3 Sqrt[1-(q)^(2)]) (3+7 Sqrt[1+3 (q)^(2)]) z+4 (2+Sqrt[1-(q)^(2)]) (43+37 Sqrt[1+3 (q)^(2)]) (z)^(2)+3 (3+Sqrt[1-(q)^(2)]) (-7+Sqrt[1+3 (q)^(2)]) (z)^(3)))) u[z]-4 (z)^(2) ((-4 (1+Sqrt[1-(q)^(2)]) (2+z)+(q)^(2) (4+3 (z)^(2))))^(2) (2 (1+Sqrt[1-(q)^(2)]-(q)^(2) z) u'[z]-(-1+z) (-2 (1+Sqrt[1-(q)^(2)])+(q)^(2) (1+z)) u''[z]);

rnEquation[5, 3, 1, q_, z_, u_] :=
  -((3 ((1+Sqrt[1-(q)^(2)]))^(8) (153 (q)^(6) (z)^(4)+16 (1+Sqrt[1-(q)^(2)]) (1+Sqrt[1+3 (q)^(2)]) (15 (1+Sqrt[1-(q)^(2)])-8 z) ((1+Sqrt[1-(q)^(2)]+z))^(2)+3 (q)^(4) (z)^(2) (200 ((1+Sqrt[1-(q)^(2)]))^(2)+56 (1+Sqrt[1-(q)^(2)]) (-1+Sqrt[1+3 (q)^(2)]) z+(49+33 Sqrt[1+3 (q)^(2)]) (z)^(2))-8 (q)^(2) (-90 (q)^(4)-720 (1+Sqrt[1-(q)^(2)])-48 (1+Sqrt[1-(q)^(2)]) (11+7 Sqrt[1+3 (q)^(2)]) z-2 (1+Sqrt[1-(q)^(2)]) (19+13 Sqrt[1+3 (q)^(2)]) (z)^(2)+(1+Sqrt[1-(q)^(2)]) (55+31 Sqrt[1+3 (q)^(2)]) (z)^(3)-4 (1+Sqrt[1+3 (q)^(2)]) (z)^(4)+(q)^(2) (360 (2+Sqrt[1-(q)^(2)])+12 (3+Sqrt[1-(q)^(2)]) (11+7 Sqrt[1+3 (q)^(2)]) z+(19+13 Sqrt[1+3 (q)^(2)]) (z)^(2)))) u[z])/((1+3 (q)^(2)+Sqrt[1+3 (q)^(2)]) (z)^(10) (4 (1+Sqrt[1-(q)^(2)]) (2+z)-(q)^(2) (4+3 (z)^(2)))))-((1)/((z)^(8)))12 ((1+Sqrt[1-(q)^(2)]))^(6) (4 (1+Sqrt[1-(q)^(2)]) (2+z)-(q)^(2) (4+3 (z)^(2))) (2 (1+Sqrt[1-(q)^(2)]-(q)^(2) z) u'[z]-(-1+z) (-2 (1+Sqrt[1-(q)^(2)])+(q)^(2) (1+z)) u''[z]);

rnEquation[5, 5, -1, q_, z_, u_] :=
  -((1)/(1+8 (q)^(2)+Sqrt[1+8 (q)^(2)]))(10872 (q)^(6) ((1+Sqrt[1-(q)^(2)]))^(2) (z)^(4)+(q)^(4) ((1+Sqrt[1-(q)^(2)]))^(2) (z)^(2) (48640 ((1+Sqrt[1-(q)^(2)]))^(2)-192 (1+Sqrt[1-(q)^(2)]) (183+41 Sqrt[1+8 (q)^(2)]) z+9 (151+23 Sqrt[1+8 (q)^(2)]) (z)^(2))+16 (1+Sqrt[1-(q)^(2)]) (1+Sqrt[1+8 (q)^(2)]) (16 (q)^(4) (140 (5+Sqrt[1-(q)^(2)])-9 z)+4 (1+Sqrt[1-(q)^(2)]) (8960-288 z+87 (z)^(2))-(q)^(2) (8960 (5+3 Sqrt[1-(q)^(2)])-576 (2+Sqrt[1-(q)^(2)]) z+87 (3+Sqrt[1-(q)^(2)]) (z)^(2)))-8 (q)^(2) (35840 (q)^(6)+8 (q)^(4) (-26880 (3+Sqrt[1-(q)^(2)])+32 (5+Sqrt[1-(q)^(2)]) (9+41 Sqrt[1+8 (q)^(2)]) z-(269+251 Sqrt[1+8 (q)^(2)]) (z)^(2))-4 (1+Sqrt[1-(q)^(2)]) (286720-1024 (9+41 Sqrt[1+8 (q)^(2)]) z+16 (269+251 Sqrt[1+8 (q)^(2)]) (z)^(2)+9 (-61+3 Sqrt[1+8 (q)^(2)]) (z)^(3))+(q)^(2) (573440 (3+2 Sqrt[1-(q)^(2)])-1024 (5+3 Sqrt[1-(q)^(2)]) (9+41 Sqrt[1+8 (q)^(2)]) z+32 (2+Sqrt[1-(q)^(2)]) (269+251 Sqrt[1+8 (q)^(2)]) (z)^(2)+9 (3+Sqrt[1-(q)^(2)]) (-61+3 Sqrt[1+8 (q)^(2)]) (z)^(3)))) u[z]-4 (z)^(2) ((-4 (1+Sqrt[1-(q)^(2)]) (16+3 z)+(q)^(2) (32+9 (z)^(2))))^(2) (2 (1+Sqrt[1-(q)^(2)]-(q)^(2) z) u'[z]-(-1+z) (-2 (1+Sqrt[1-(q)^(2)])+(q)^(2) (1+z)) u''[z]);

rnEquation[5, 5, 1, q_, z_, u_] :=
  -((((1+Sqrt[1-(q)^(2)]))^(8) (10872 (q)^(6) (z)^(4)+16 (1+Sqrt[1-(q)^(2)]) (1+Sqrt[1+8 (q)^(2)]) (35 (1+Sqrt[1-(q)^(2)])-8 z) ((8+8 Sqrt[1-(q)^(2)]+3 z))^(2)+(q)^(4) (z)^(2) (48640 ((1+Sqrt[1-(q)^(2)]))^(2)+192 (1+Sqrt[1-(q)^(2)]) (-101+41 Sqrt[1+8 (q)^(2)]) z+9 (407+279 Sqrt[1+8 (q)^(2)]) (z)^(2))-8 (q)^(2) (-35840 (q)^(4)-286720 (1+Sqrt[1-(q)^(2)])-1024 (1+Sqrt[1-(q)^(2)]) (73+41 Sqrt[1+8 (q)^(2)]) z+16 (1+Sqrt[1-(q)^(2)]) (43+61 Sqrt[1+8 (q)^(2)]) (z)^(2)+3 (1+Sqrt[1-(q)^(2)]) (485+293 Sqrt[1+8 (q)^(2)]) (z)^(3)-36 (1+Sqrt[1+8 (q)^(2)]) (z)^(4)+8 (q)^(2) (17920 (2+Sqrt[1-(q)^(2)])+32 (3+Sqrt[1-(q)^(2)]) (73+41 Sqrt[1+8 (q)^(2)]) z-(43+61 Sqrt[1+8 (q)^(2)]) (z)^(2)))) u[z])/((1+8 (q)^(2)+Sqrt[1+8 (q)^(2)]) (z)^(10) (4 (1+Sqrt[1-(q)^(2)]) (16+3 z)-(q)^(2) (32+9 (z)^(2)))))-((1)/((z)^(8)))4 ((1+Sqrt[1-(q)^(2)]))^(6) (4 (1+Sqrt[1-(q)^(2)]) (16+3 z)-(q)^(2) (32+9 (z)^(2))) (2 (1+Sqrt[1-(q)^(2)]-(q)^(2) z) u'[z]-(-1+z) (-2 (1+Sqrt[1-(q)^(2)])+(q)^(2) (1+z)) u''[z]);

rnEquation[5, 7, -1, q_, z_, u_] :=
  -((1)/(1+15 (q)^(2)+Sqrt[1+15 (q)^(2)]))(4365 (q)^(6) ((1+Sqrt[1-(q)^(2)]))^(2) (z)^(4)+3 (q)^(4) ((1+Sqrt[1-(q)^(2)]))^(2) (z)^(2) (8200 ((1+Sqrt[1-(q)^(2)]))^(2)-40 (1+Sqrt[1-(q)^(2)]) (117+23 Sqrt[1+15 (q)^(2)]) z+(97+17 Sqrt[1+15 (q)^(2)]) (z)^(2))+16 (1+Sqrt[1-(q)^(2)]) (1+Sqrt[1+15 (q)^(2)]) (15 (q)^(4) (105 (5+Sqrt[1-(q)^(2)])-2 z)+4 (1+Sqrt[1-(q)^(2)]) (6300-60 z+19 (z)^(2))-(q)^(2) (6300 (5+3 Sqrt[1-(q)^(2)])-120 (2+Sqrt[1-(q)^(2)]) z+19 (3+Sqrt[1-(q)^(2)]) (z)^(2)))-8 (q)^(2) (47250 (q)^(6)+5 (q)^(4) (-56700 (3+Sqrt[1-(q)^(2)])+60 (5+Sqrt[1-(q)^(2)]) (3+23 Sqrt[1+15 (q)^(2)]) z-(155+149 Sqrt[1+15 (q)^(2)]) (z)^(2))-4 (1+Sqrt[1-(q)^(2)]) (378000-1200 (3+23 Sqrt[1+15 (q)^(2)]) z+10 (155+149 Sqrt[1+15 (q)^(2)]) (z)^(2)+3 (-39+Sqrt[1+15 (q)^(2)]) (z)^(3))+(q)^(2) (756000 (3+2 Sqrt[1-(q)^(2)])-1200 (5+3 Sqrt[1-(q)^(2)]) (3+23 Sqrt[1+15 (q)^(2)]) z+20 (2+Sqrt[1-(q)^(2)]) (155+149 Sqrt[1+15 (q)^(2)]) (z)^(2)+3 (3+Sqrt[1-(q)^(2)]) (-39+Sqrt[1+15 (q)^(2)]) (z)^(3)))) u[z]-4 (z)^(2) ((-4 (1+Sqrt[1-(q)^(2)]) (10+z)+(q)^(2) (20+3 (z)^(2))))^(2) (2 (1+Sqrt[1-(q)^(2)]-(q)^(2) z) u'[z]-(-1+z) (-2 (1+Sqrt[1-(q)^(2)])+(q)^(2) (1+z)) u''[z]);

rnEquation[5, 7, 1, q_, z_, u_] :=
  -((3 ((1+Sqrt[1-(q)^(2)]))^(8) (4365 (q)^(6) (z)^(4)+16 (1+Sqrt[1-(q)^(2)]) (1+Sqrt[1+15 (q)^(2)]) (63 (1+Sqrt[1-(q)^(2)])-8 z) ((5+5 Sqrt[1-(q)^(2)]+z))^(2)+3 (q)^(4) (z)^(2) (8200 ((1+Sqrt[1-(q)^(2)]))^(2)+40 (1+Sqrt[1-(q)^(2)]) (-71+23 Sqrt[1+15 (q)^(2)]) z+(257+177 Sqrt[1+15 (q)^(2)]) (z)^(2))-8 (q)^(2) (-47250 (q)^(4)-378000 (1+Sqrt[1-(q)^(2)])-1200 (1+Sqrt[1-(q)^(2)]) (43+23 Sqrt[1+15 (q)^(2)]) z+10 (1+Sqrt[1-(q)^(2)]) (61+67 Sqrt[1+15 (q)^(2)]) (z)^(2)+(1+Sqrt[1-(q)^(2)]) (311+191 Sqrt[1+15 (q)^(2)]) (z)^(3)-4 (1+Sqrt[1+15 (q)^(2)]) (z)^(4)+5 (q)^(2) (37800 (2+Sqrt[1-(q)^(2)])+60 (3+Sqrt[1-(q)^(2)]) (43+23 Sqrt[1+15 (q)^(2)]) z-(61+67 Sqrt[1+15 (q)^(2)]) (z)^(2)))) u[z])/((1+15 (q)^(2)+Sqrt[1+15 (q)^(2)]) (z)^(10) (4 (1+Sqrt[1-(q)^(2)]) (10+z)-(q)^(2) (20+3 (z)^(2)))))-((1)/((z)^(8)))12 ((1+Sqrt[1-(q)^(2)]))^(6) (4 (1+Sqrt[1-(q)^(2)]) (10+z)-(q)^(2) (20+3 (z)^(2))) (2 (1+Sqrt[1-(q)^(2)]-(q)^(2) z) u'[z]-(-1+z) (-2 (1+Sqrt[1-(q)^(2)])+(q)^(2) (1+z)) u''[z]);

rnEquation[10, 2, -1, q_, z_, u_] :=
  -((2 ((1+Sqrt[1-(q)^(2)]))^(2) (37120 (q)^(6) (z)^(4)+9 ((1+Sqrt[1-(q)^(2)]))^(2) (9+Sqrt[81+40 (q)^(2)]) (225 ((1+Sqrt[1-(q)^(2)]))^(2)-9640 (1+Sqrt[1-(q)^(2)]) z+72 (z)^(2))+8 (q)^(4) (z)^(2) (82725 ((1+Sqrt[1-(q)^(2)]))^(2)-60 (1+Sqrt[1-(q)^(2)]) (664+259 Sqrt[81+40 (q)^(2)]) z+4 (2349-229 Sqrt[81+40 (q)^(2)]) (z)^(2))+(q)^(2) (1+Sqrt[1-(q)^(2)]) (9000 ((1+Sqrt[1-(q)^(2)]))^(3)-100 ((1+Sqrt[1-(q)^(2)]))^(2) (3856+259 Sqrt[81+40 (q)^(2)]) z+15 (1+Sqrt[1-(q)^(2)]) (89535+10823 Sqrt[81+40 (q)^(2)]) (z)^(2)+288 (-2241+241 Sqrt[81+40 (q)^(2)]) (z)^(3))) u[z])/((40 (q)^(2)+9 (9+Sqrt[81+40 (q)^(2)])) ((-2 (1+Sqrt[1-(q)^(2)]) (5+18 z)+(q)^(2) (5+32 (z)^(2))))^(2)))+14 z ((1+Sqrt[1-(q)^(2)]) (-8+z)+(q)^(2) (4+3 (z)^(2))) u'[z]+7 z (-2 (1+Sqrt[1-(q)^(2)]) (-1+z)+(q)^(2) (-1+(z)^(2))) (8 u'[z]+7 z u''[z]);

rnEquation[10, 2, 1, q_, z_, u_] :=
  -((2 ((1+Sqrt[1-(q)^(2)]))^(2) (37120 (q)^(6) (z)^(4)+9 (1+Sqrt[1-(q)^(2)]) (9+Sqrt[81+40 (q)^(2)]) (9+9 Sqrt[1-(q)^(2)]-49 z) ((5+5 Sqrt[1-(q)^(2)]+36 z))^(2)+8 (q)^(4) (z)^(2) (82725 ((1+Sqrt[1-(q)^(2)]))^(2)+60 (1+Sqrt[1-(q)^(2)]) (3998+259 Sqrt[81+40 (q)^(2)]) z+4 (11169+751 Sqrt[81+40 (q)^(2)]) (z)^(2))+(q)^(2) (9000 ((1+Sqrt[1-(q)^(2)]))^(4)+100 ((1+Sqrt[1-(q)^(2)]))^(3) (806+259 Sqrt[81+40 (q)^(2)]) z+15 ((1+Sqrt[1-(q)^(2)]))^(2) (73407+9031 Sqrt[81+40 (q)^(2)]) (z)^(2)+72 (1+Sqrt[1-(q)^(2)]) (18693+4037 Sqrt[81+40 (q)^(2)]) (z)^(3)+63504 (9+Sqrt[81+40 (q)^(2)]) (z)^(4))) u[z])/((40 (q)^(2)+9 (9+Sqrt[81+40 (q)^(2)])) ((-2 (1+Sqrt[1-(q)^(2)]) (5+18 z)+(q)^(2) (5+32 (z)^(2))))^(2)))+14 z ((1+Sqrt[1-(q)^(2)]) (-8+z)+(q)^(2) (4+3 (z)^(2))) u'[z]+7 z (-2 (1+Sqrt[1-(q)^(2)]) (-1+z)+(q)^(2) (-1+(z)^(2))) (8 u'[z]+7 z u''[z]);

rnEquation[10, 3, -1, q_, z_, u_] :=
  (2 ((1+Sqrt[-(q)^(2)+(1)^(2)]))^(2) (88 (q)^(6) (1815-39105 (z)^(2)+5728 (z)^(4))+72 (1815-11924 z+1206 (z)^(2)) (1)^(4) (1+Sqrt[-(q)^(2)+(1)^(2)]) (9 1+Sqrt[88 (q)^(2)+81 (1)^(2)])+(q)^(4) (3 (-376915+2098624 z+1096821 (z)^(2)-757504 (z)^(3)+154656 (z)^(4)) (1)^(2)-13244 z (-11+24 (z)^(2)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[88 (q)^(2)+81 (1)^(2)]+1 (17056 (z)^(4) Sqrt[88 (q)^(2)+81 (1)^(2)]+33 (z)^(2) (208560 Sqrt[-(q)^(2)+(1)^(2)]-14249 Sqrt[88 (q)^(2)+81 (1)^(2)])-1815 (352 Sqrt[-(q)^(2)+(1)^(2)]-9 Sqrt[88 (q)^(2)+81 (1)^(2)])-1056 (z)^(3) (2152 Sqrt[-(q)^(2)+(1)^(2)]+301 Sqrt[88 (q)^(2)+81 (1)^(2)])+484 z (4336 Sqrt[-(q)^(2)+(1)^(2)]+903 Sqrt[88 (q)^(2)+81 (1)^(2)])))+2 (q)^(2) (1)^(2) ((50820-1299716 z+3396645 (z)^(2)-1045872 (z)^(3)) (1)^(2)+(-32670-184052 z+470217 (z)^(2)+39024 (z)^(3)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[88 (q)^(2)+81 (1)^(2)]+1 (-44 z (73441 Sqrt[-(q)^(2)+(1)^(2)]-695 Sqrt[88 (q)^(2)+81 (1)^(2)])-144 (z)^(3) (7263 Sqrt[-(q)^(2)+(1)^(2)]-271 Sqrt[88 (q)^(2)+81 (1)^(2)])+3630 (95 Sqrt[-(q)^(2)+(1)^(2)]-18 Sqrt[88 (q)^(2)+81 (1)^(2)])+(z)^(2) (3592017 Sqrt[-(q)^(2)+(1)^(2)]+448509 Sqrt[88 (q)^(2)+81 (1)^(2)])))) u[z])/(((q)^(2) (11+32 (z)^(2))-2 (11+18 z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) (88 (q)^(2)+9 1 (9 1+Sqrt[88 (q)^(2)+81 (1)^(2)])))-49 (z)^(2) (-(q)^(2) (11+32 (z)^(2))+2 (11+18 z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) ((-2 (q)^(2) z+2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u'[z]-(-1+z) ((q)^(2) (1+z)-2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u''[z]);

rnEquation[10, 3, 1, q_, z_, u_] :=
  -((2 ((1+Sqrt[-(q)^(2)+(1)^(2)]))^(2) (-88 (q)^(6) (1815-39105 (z)^(2)+5728 (z)^(4))+36 ((11+18 z))^(2) (-30+49 z) (1)^(4) (1+Sqrt[-(q)^(2)+(1)^(2)]) (9 1+Sqrt[88 (q)^(2)+81 (1)^(2)])-(q)^(4) (3 (-376915-523688 z+1806453 (z)^(2)+1149632 (z)^(3)+361632 (z)^(4)) (1)^(2)+13244 z (-11+24 (z)^(2)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[88 (q)^(2)+81 (1)^(2)]+1 (86048 (z)^(4) Sqrt[88 (q)^(2)+81 (1)^(2)]+33 (z)^(2) (208560 Sqrt[-(q)^(2)+(1)^(2)]-7081 Sqrt[88 (q)^(2)+81 (1)^(2)])-1815 (352 Sqrt[-(q)^(2)+(1)^(2)]-9 Sqrt[88 (q)^(2)+81 (1)^(2)])+1056 (z)^(3) (3266 Sqrt[-(q)^(2)+(1)^(2)]+301 Sqrt[88 (q)^(2)+81 (1)^(2)])-484 z (1082 Sqrt[-(q)^(2)+(1)^(2)]+903 Sqrt[88 (q)^(2)+81 (1)^(2)])))-(q)^(2) (1)^(2) ((101640+648659 z+4495050 (z)^(2)-2413800 (z)^(3)+571536 (z)^(4)) (1)^(2)+(-65340+529177 z+467346 (z)^(2)+42264 (z)^(3)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[88 (q)^(2)+81 (1)^(2)]+1 (63504 (z)^(4) Sqrt[88 (q)^(2)+81 (1)^(2)]-72 (z)^(3) (33525 Sqrt[-(q)^(2)+(1)^(2)]-587 Sqrt[88 (q)^(2)+81 (1)^(2)])+7260 (95 Sqrt[-(q)^(2)+(1)^(2)]-18 Sqrt[88 (q)^(2)+81 (1)^(2)])+11 z (146611 Sqrt[-(q)^(2)+(1)^(2)]+38369 Sqrt[88 (q)^(2)+81 (1)^(2)])+6 (z)^(2) (487707 Sqrt[-(q)^(2)+(1)^(2)]+106943 Sqrt[88 (q)^(2)+81 (1)^(2)])))) u[z])/(((q)^(2) (11+32 (z)^(2))-2 (11+18 z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) (88 (q)^(2)+9 1 (9 1+Sqrt[88 (q)^(2)+81 (1)^(2)]))))-49 (z)^(2) (-(q)^(2) (11+32 (z)^(2))+2 (11+18 z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) ((-2 (q)^(2) z+2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u'[z]-(-1+z) ((q)^(2) (1+z)-2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u''[z]);

rnEquation[10, 4, -1, q_, z_, u_] :=
  (6 ((1+Sqrt[-(q)^(2)+(1)^(2)]))^(2) (16 (q)^(6) (594-5763 (z)^(2)+944 (z)^(4))+1296 (11-34 z+4 (z)^(2)) (1)^(4) (1+Sqrt[-(q)^(2)+(1)^(2)]) (3 1+Sqrt[16 (q)^(2)+9 (1)^(2)])+(q)^(4) (3 (-23562+58752 z+39575 (z)^(2)-20736 (z)^(3)+2832 (z)^(4)) (1)^(2)-4200 z (-3+4 (z)^(2)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[16 (q)^(2)+9 (1)^(2)]+1 (1264 (z)^(4) Sqrt[16 (q)^(2)+9 (1)^(2)]+3 (z)^(2) (61472 Sqrt[-(q)^(2)+(1)^(2)]-9123 Sqrt[16 (q)^(2)+9 (1)^(2)])-594 (64 Sqrt[-(q)^(2)+(1)^(2)]-3 Sqrt[16 (q)^(2)+9 (1)^(2)])+216 z (272 Sqrt[-(q)^(2)+(1)^(2)]+175 Sqrt[16 (q)^(2)+9 (1)^(2)])-96 (z)^(3) (648 Sqrt[-(q)^(2)+(1)^(2)]+175 Sqrt[16 (q)^(2)+9 (1)^(2)])))-18 (q)^(2) (1)^(2) (3 (-616+2516 z-2289 (z)^(2)+648 (z)^(3)) (1)^(2)+(396+2188 z-3041 (z)^(2)-136 (z)^(3)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[16 (q)^(2)+9 (1)^(2)]+1 (-3036 Sqrt[-(q)^(2)+(1)^(2)]+792 Sqrt[16 (q)^(2)+9 (1)^(2)]+8 (z)^(3) (243 Sqrt[-(q)^(2)+(1)^(2)]-17 Sqrt[16 (q)^(2)+9 (1)^(2)])+4 z (2805 Sqrt[-(q)^(2)+(1)^(2)]+241 Sqrt[16 (q)^(2)+9 (1)^(2)])-(z)^(2) (7299 Sqrt[-(q)^(2)+(1)^(2)]+2897 Sqrt[16 (q)^(2)+9 (1)^(2)])))) u[z])/(((q)^(2) (9+16 (z)^(2))-18 (1+z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) (16 (q)^(2)+3 1 (3 1+Sqrt[16 (q)^(2)+9 (1)^(2)])))-49 (z)^(2) (-(q)^(2) (9+16 (z)^(2))+18 (1+z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) ((-2 (q)^(2) z+2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u'[z]-(-1+z) ((q)^(2) (1+z)-2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u''[z]);

rnEquation[10, 4, 1, q_, z_, u_] :=
  -((6 ((1+Sqrt[-(q)^(2)+(1)^(2)]))^(2) (-16 (q)^(6) (594-5763 (z)^(2)+944 (z)^(4))+324 ((1+z))^(2) (-44+49 z) (1)^(4) (1+Sqrt[-(q)^(2)+(1)^(2)]) (3 1+Sqrt[16 (q)^(2)+9 (1)^(2)])-(q)^(4) (3 (-23562-16848 z+59735 (z)^(2)+12864 (z)^(3)+5968 (z)^(4)) (1)^(2)+4200 z (-3+4 (z)^(2)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[16 (q)^(2)+9 (1)^(2)]+1 (4400 (z)^(4) Sqrt[16 (q)^(2)+9 (1)^(2)]+3 (z)^(2) (61472 Sqrt[-(q)^(2)+(1)^(2)]-2403 Sqrt[16 (q)^(2)+9 (1)^(2)])-594 (64 Sqrt[-(q)^(2)+(1)^(2)]-3 Sqrt[16 (q)^(2)+9 (1)^(2)])-216 z (78 Sqrt[-(q)^(2)+(1)^(2)]+175 Sqrt[16 (q)^(2)+9 (1)^(2)])+96 (z)^(3) (402 Sqrt[-(q)^(2)+(1)^(2)]+175 Sqrt[16 (q)^(2)+9 (1)^(2)])))-9 (q)^(2) (1)^(2) ((3696+4329 z+4074 (z)^(2)-6996 (z)^(3)+588 (z)^(4)) (1)^(2)+(-792+5249 z+1602 (z)^(2)-764 (z)^(3)) Sqrt[-(q)^(2)+(1)^(2)] Sqrt[16 (q)^(2)+9 (1)^(2)]+1 (196 (z)^(4) Sqrt[16 (q)^(2)+9 (1)^(2)]+264 (23 Sqrt[-(q)^(2)+(1)^(2)]-6 Sqrt[16 (q)^(2)+9 (1)^(2)])-4 (z)^(3) (1749 Sqrt[-(q)^(2)+(1)^(2)]+191 Sqrt[16 (q)^(2)+9 (1)^(2)])+6 (z)^(2) (193 Sqrt[-(q)^(2)+(1)^(2)]+429 Sqrt[16 (q)^(2)+9 (1)^(2)])+z (6435 Sqrt[-(q)^(2)+(1)^(2)]+4547 Sqrt[16 (q)^(2)+9 (1)^(2)])))) u[z])/(((q)^(2) (9+16 (z)^(2))-18 (1+z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) (16 (q)^(2)+3 1 (3 1+Sqrt[16 (q)^(2)+9 (1)^(2)]))))-49 (z)^(2) (-(q)^(2) (9+16 (z)^(2))+18 (1+z) 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) ((-2 (q)^(2) z+2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u'[z]-(-1+z) ((q)^(2) (1+z)-2 1 (1+Sqrt[-(q)^(2)+(1)^(2)])) u''[z]);



(* Saved data are keyed by multipole, with rows {q/mu, S, Z}. *)
rnNumericalDataFile[d : (5 | 10)] :=
  FileNameJoin[{rnNumericalDirectory, "RNLoveDataD" <> ToString[d] <> ".wl"}];

rnLoadNumericalData::missing = "No saved data for D=`1`. Run rnSaveNumericalData[`1`] once.";
rnLoadNumericalData[d : (5 | 10)] := Module[{file = rnNumericalDataFile[d]},
  If[FileExistsQ[file], Get[file], Message[rnLoadNumericalData::missing, d]; $Failed]
];

rnSaveNumericalData[d : (5 | 10), charges_: Automatic, parallel_: True] := Module[{qs, data, file},
  qs = If[charges === Automatic, If[d == 5, Append[Range[0, 9]/10, rnD5NumericalMaxCharge], Range[9]/10], charges];
  data = rnNumericalData[d, qs, parallel];
  If[!AssociationQ[data] || !AllTrue[Values[data], Length[#] > 0 &], Return[$Failed]];
  file = rnNumericalDataFile[d];
  If[Check[Put[data, file], $Failed] === $Failed, $Failed, file]
];
