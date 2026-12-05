(* ::Package:: *)

(* Load this file, then call rnLoveFigureD5[] or rnLoveFigureD10[]. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "RNLoveNumerical.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "RNLoveClosedForm.wl"}]];

rnLoveFigureD5[] := rnLoveFigure[5, rnLoadNumericalData[5]];
rnLoveFigureD10[] := rnLoveFigure[10, rnLoadNumericalData[10]];

rnLoveFigure[5] := rnLoveFigureD5[];
rnLoveFigure[10] := rnLoveFigureD10[];

(* Optionally reuse an existing association, e.g. rnLoveFigure[10, data]. *)
rnLoveFigure[d : (5 | 10), $Failed] := $Failed;
rnLoveFigure[d : (5 | 10), numerical_Association] := Module[
  {ls = rnNumericalModes[d], analytic, points, colors, markers, lineStyles, labels,
   xTicks = N[Range[0, 5]/5], yTicks, yRanges, mathLabel, channelLabels, panel},
  analytic = rnClosedData[d, N[Range[0, If[d == 5, 999, 990]]/1000]];
  points = Lookup[numerical, ls];
  If[!AllTrue[points, MatrixQ[#, NumberQ] &], Return[$Failed]];
  If[d == 5, points = (Select[#, First[#] <= rnD5NumericalMaxCharge &] &) /@ points];
  (* Alternate existing charge samples for the two nearly overlapping D5 curves. *)
  If[d == 5 && Length[points[[2]]] > 2 &&
      (First /@ points[[2]]) === (First /@ points[[3]]),
    points[[2]] = Append[points[[2, 1 ;; -2 ;; 2]], Last[points[[2]]]];
    points[[3]] = Append[points[[3, 2 ;; -2 ;; 2]], Last[points[[3]]]]];
  colors = RGBColor @@@ {{.13, .55, .74}, {.81, .24, .18}, {.91, .48, .12}};
  lineStyles = ConstantArray[Directive[Black, Thickness[.002]], Length[ls]];
  If[d == 5, colors = colors[[{3, 2, 1}]]];
  markers = MapThread[{Style[#1, #2], 11} &,
    {If[d == 5, {"\[FilledCircle]", "\[FilledSquare]", "\[FilledUpTriangle]"},
      {"\[FilledUpTriangle]", "\[FilledSquare]", "\[FilledCircle]"}], colors}];
  mathLabel[expr_] := Style[TraditionalForm[expr], FontFamily -> "Times New Roman", 19];
  channelLabels = {HoldForm[Subscript[k, S]], HoldForm[Subscript[k, Z]]};
  labels = (Style[Row[{"D",  " = ", d, ",  ",
      "\[ScriptL]", " = ", #}],
      FontFamily -> "Times New Roman", 13] &) /@ ls;
  yRanges = If[d == 5, {{-.0167, .0004}, {-.063, .001}}, {{-25, 150}, {-250, 1500}}];
  yTicks = If[d == 5, {N[Range[-3, 0]/200], N[Range[-6, 0]/100]},
    {Range[-25, 150, 25], Range[-250, 1500, 250]}];


  panel[i_] := ListPlot[
    (#[[All, {1, i + 1}]] &) /@ Join[Lookup[analytic, ls], points],
    Joined -> {True, True, True, False, False, False},
    PlotStyle -> Join[lineStyles, colors],
    PlotMarkers -> Join[ConstantArray[None, 3], markers],
    PlotLegends -> Placed[
      PointLegend[colors, labels, LegendMarkers -> markers,
        LabelStyle -> {FontFamily -> "Times", FontSize -> 13},
        LegendLayout -> "Column", LegendMarkerSize -> 10,
        LegendFunction -> (Framed[#, RoundingRadius -> 5,
          FrameStyle -> Gray, Background -> White] &)],
      If[d == 5, {.2, .35}, {.18, .78}]],
    Frame -> True, Axes -> False,
    FrameStyle -> Directive[Black, Thickness[.002]],
    FrameLabel -> {{mathLabel[channelLabels[[i]]], None},
      {mathLabel["q/\[Mu]"], None}},
    FrameTicksStyle -> Directive[FontFamily -> "Times New Roman", FontSize -> 14],
    FrameTicks -> {{yTicks[[i]], Automatic}, {xTicks, None}},
    GridLines -> {xTicks, yTicks[[i]]},
    GridLinesStyle -> Directive[GrayLevel[.83], AbsoluteThickness[.5]],
    PlotRange -> {{-.02, 1.02}, yRanges[[i]]},
    PlotRangePadding -> None,
    ImageSize -> 500, AspectRatio -> 2/3,
    ImagePadding -> {{64, 13}, {54, 33}}];

  GraphicsRow[panel /@ {1, 2}, Spacings -> 0, ImageSize -> 1000]
]

(* fig = rnLoveFigureD10[]; *)
(* Export["D10-comparison.pdf", fig]; *)

















