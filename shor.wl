(* ::Package:: *)

(* ::Title:: *)
(*Simulating Shor's Algorithm in Mathematica*)


(* ::Text:: *)
(*PHSCS 230 Computational Physics -- Cayman Quinn & Livy Arbuckle*)
(*Usage: open in Mathematica and evaluate section by section, or run everything with*)
(*    Get["shor.wl"]       (PNG files are written next to this file)*)
(*Self-contained: only built-in Wolfram Language functions are used.*)


(* ::Section:: *)
(*0. Conventions*)


(* ::Text:: *)
(*QUBIT ORDERING (big-endian, the same convention KroneckerProduct uses):*)
(*  qubit 1 is the LEFTMOST tensor factor and the MOST significant bit.*)
(*  |b1 b2 ... bn>  <->  basis index i = Sum_k b_k 2^(n-k)   (0-based),*)
(*  which is position i+1 in a Mathematica list.*)
(*  An operator acting on the whole register is KroneckerProduct[g1, g2, ..., gn].*)
(*Shor registers: |x>_count (m qubits, qubits 1..m)  \[CircleTimes]  |y>_work (w qubits, qubits m+1..m+w),*)
(*  index = x 2^w + y,  w = Ceiling[Log2[N]],  m = 2w  (so 15 -> 8+4 = 12 qubits).*)
(*NOTE: N, C, D, E, I are protected built-ins, so the number being factored is called nN.*)


(* ::Section:: *)
(*1. Single-qubit gates*)


HGate = {{1, 1}, {1, -1}}/Sqrt[2];      (* H|0> = (|0>+|1>)/Sqrt2 *)
XGate = {{0, 1}, {1, 0}};
YGate = {{0, -I}, {I, 0}};
ZGate = {{1, 0}, {0, -1}};
SGate = {{1, 0}, {0, I}};                (* S = P(Pi/2) *)
TGate = {{1, 0}, {0, Exp[I Pi/4]}};      (* T = P(Pi/4) *)
idGate = IdentityMatrix[2];

(* Rotation gates  R_a(theta) = Exp[-I theta sigma_a / 2] = Cos(theta/2) 1 - I Sin(theta/2) sigma_a *)
Rx[theta_] := {{Cos[theta/2], -I Sin[theta/2]}, {-I Sin[theta/2], Cos[theta/2]}};
Ry[theta_] := {{Cos[theta/2], -Sin[theta/2]}, {Sin[theta/2], Cos[theta/2]}};
Rz[theta_] := {{Exp[-I theta/2], 0}, {0, Exp[I theta/2]}};

(* Phase gate  P(phi) = diag(1, e^{i phi}) = e^{i phi/2} Rz(phi) *)
PGate[phi_] := {{1, 0}, {0, Exp[I phi]}};

(* General single-qubit gate (OpenQASM / Qiskit convention)
   U3(theta,phi,lambda) = [[Cos(t/2), -e^{i l} Sin(t/2)], [e^{i p} Sin(t/2), e^{i(p+l)} Cos(t/2)]] *)
U3[theta_, phi_, lambda_] := {
   {Cos[theta/2], -Exp[I lambda] Sin[theta/2]},
   {Exp[I phi] Sin[theta/2], Exp[I (phi + lambda)] Cos[theta/2]}};


(* ::Subsection:: *)
(*1a. Symbolic verification*)


(* U is unitary  <=>  U^dagger U = 1.
   Free symbols (theta, phi, ...) are taken to be REAL, so  Conjugate[f(theta)] = f(theta) with i -> -i;
   exact numeric matrices use the ordinary ConjugateTranspose. *)
conjReal[expr_] := expr /. Complex[re_, im_] :> Complex[re, -im];
daggerOf[mm_] := If[AllTrue[Flatten[mm], NumericQ], ConjugateTranspose[mm], Transpose[conjReal[mm]]];
unitaryQ[m_] := Module[{mm = Normal[m]},
   And @@ Flatten[Map[PossibleZeroQ,
      Simplify[daggerOf[mm] . mm - IdentityMatrix[Length[mm]]], {2}]]];

(* matrix equality up to Simplify (PossibleZeroQ also tests numerically) *)
sameQ[a_, b_] := And @@ Flatten[Map[PossibleZeroQ, Simplify[Normal[a] - Normal[b]], {2}]];

gateChecks[] := <|
   "H unitary" -> unitaryQ[HGate], "X unitary" -> unitaryQ[XGate],
   "Y unitary" -> unitaryQ[YGate], "Z unitary" -> unitaryQ[ZGate],
   "S unitary" -> unitaryQ[SGate], "T unitary" -> unitaryQ[TGate],
   "Rx unitary" -> unitaryQ[Rx[th]], "Ry unitary" -> unitaryQ[Ry[th]],
   "Rz unitary" -> unitaryQ[Rz[th]], "P unitary" -> unitaryQ[PGate[ph]],
   "U3 unitary" -> unitaryQ[U3[th, ph, la]],
   "HZH == X" -> sameQ[HGate . ZGate . HGate, XGate],
   "HXH == Z" -> sameQ[HGate . XGate . HGate, ZGate],
   "Rx(Pi) == -I X" -> sameQ[Rx[Pi], -I XGate],
   "Ry(Pi) == -I Y" -> sameQ[Ry[Pi], -I YGate],
   "Rz(Pi) == -I Z" -> sameQ[Rz[Pi], -I ZGate],
   "S.S == Z" -> sameQ[SGate . SGate, ZGate],
   "T.T == S" -> sameQ[TGate . TGate, SGate],
   "P(phi) == e^(i phi/2) Rz(phi)" -> sameQ[PGate[ph], Exp[I ph/2] Rz[ph]],
   "Rz(a).Rz(b) == Rz(a+b)" -> sameQ[Rz[al] . Rz[be], Rz[al + be]],
   "U3(t,-Pi/2,Pi/2) == Rx(t)" -> sameQ[U3[th, -Pi/2, Pi/2], Rx[th]],
   "U3(t,0,0) == Ry(t)" -> sameQ[U3[th, 0, 0], Ry[th]],
   "Rx(t) == MatrixExp[-I t X/2]" -> sameQ[MatrixExp[-I th XGate/2], Rx[th]],
   "Ry(t) == MatrixExp[-I t Y/2]" -> sameQ[MatrixExp[-I th YGate/2], Ry[th]]
   |>;


(* ::Section:: *)
(*2. Multi-qubit helpers (sparse Kronecker products)*)


P0 = {{1, 0}, {0, 0}};   (* |0><0| *)
P1 = {{0, 0}, {0, 1}};   (* |1><1| *)

(* Kronecker product with the given 2x2 matrices on the listed qubits, identity elsewhere.
   ops is an Association  qubit -> matrix,  e.g. <|2 -> XGate, 5 -> ZGate|>. *)
onQubits[ops_Association, n_Integer] :=
  Fold[KroneckerProduct, First[#], Rest[#]] &[
   Table[SparseArray[Lookup[ops, k, idGate]], {k, n}]];

(* gate g on qubit k of an n-qubit register:  1_{2^(k-1)} \[CircleTimes] g \[CircleTimes] 1_{2^(n-k)} *)
embed[g_, k_Integer, n_Integer] := onQubits[<|k -> g|>, n];

(* controlled-U (control c, single-qubit target t):  |0><0|_c \[CircleTimes] 1  +  |1><1|_c \[CircleTimes] U_t *)
controlled[u_, c_Integer, t_Integer, n_Integer] :=
  onQubits[<|c -> P0|>, n] + onQubits[<|c -> P1, t -> u|>, n];

cnot[c_, t_, n_] := controlled[XGate, c, t, n];
cphase[phi_, c_, t_, n_] := controlled[PGate[phi], c, t, n];   (* diag(1,1,1,e^{i phi}) on (c,t) *)
swap[i_, j_, n_] := cnot[i, j, n] . cnot[j, i, n] . cnot[i, j, n];

basisKet[bits_List] := SparseArray[{FromDigits[bits, 2] + 1 -> 1}, 2^Length[bits]];

helperChecks[] := <|
   "CNOT(1->2)" -> (Normal[cnot[1, 2, 2]] ===
      {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}}),
   "SWAP(1,2)" -> (Normal[swap[1, 2, 2]] ===
      {{1, 0, 0, 0}, {0, 0, 1, 0}, {0, 1, 0, 0}, {0, 0, 0, 1}}),
   "CNOT.H|00> = Bell" -> sameQ[{Normal[cnot[1, 2, 2] . embed[HGate, 1, 2] . basisKet[{0, 0}]]},
      {{1, 0, 0, 1}/Sqrt[2]}],
   "X on qubit 1 of 3: |000> -> |100>" ->
    (Normal[embed[XGate, 1, 3] . basisKet[{0, 0, 0}]] === Normal[basisKet[{1, 0, 0}]]),
   "SWAP(1,3) unitary" -> unitaryQ[swap[1, 3, 3]],
   "CP(phi) unitary" -> unitaryQ[cphase[ph, 1, 2, 2]]
   |>;


(* ::Section:: *)
(*3. Quantum Fourier transform*)


(* QFT on m qubits, M = 2^m:
     QFT|x> = (1/Sqrt[M]) Sum_{k=0}^{M-1} e^{+2 Pi i x k / M} |k>,     F_{kx} = omega^{kx}/Sqrt[M],  omega = e^{2 Pi i/M}
   Mathematica's default Fourier (FourierParameters -> {0, 1}) is exactly
     v_s = (1/Sqrt[M]) Sum_r u_r e^{+2 Pi i (r-1)(s-1)/M},
   so  Fourier[u] == qftMatrix[m].u  and  InverseFourier[u] == QFT^dagger.u   (same sign, same 1/Sqrt[M]). *)
qftMatrix[m_Integer] := With[{dim = 2^m},
   Table[Exp[2 Pi I j k/dim], {j, 0, dim - 1}, {k, 0, dim - 1}]/Sqrt[dim]];

(* Gate-level QFT (Nielsen & Chuang Fig. 5.1) on qubits 1..m of an nq-qubit register,
   in order of application: for j=1..m { H_j ; CP(2 Pi/2^(k-j+1)) control k, target j, k=j+1..m },
   then SWAP(j, m+1-j) to undo the bit reversal.
   qftSpecs gives the gate list symbolically; specToGate builds one sparse 2^nq x 2^nq matrix at a time
   (so a big circuit never has to hold all of its matrices in memory at once). *)
qftSpecs[m_Integer] := Join[
   Flatten[Table[Prepend[Table[{"CP", 2 Pi/2^(k - j + 1), k, j}, {k, j + 1, m}], {"H", j}], {j, m}], 1],
   Table[{"SWAP", j, m + 1 - j}, {j, Floor[m/2]}]];
specToGate[{"H", j_}, nq_] := N@embed[HGate, j, nq];
specToGate[{"CP", phi_, c_, t_}, nq_] := N@cphase[phi, c, t, nq];
specToGate[{"SWAP", i_, j_}, nq_] := N@swap[i, j, nq];

qftGates[m_Integer, nq_Integer] := specToGate[#, nq] & /@ qftSpecs[m];
inverseQFTGates[m_Integer, nq_Integer] := ConjugateTranspose /@ Reverse[qftGates[m, nq]];

(* apply QFT^dagger to the first m qubits of psi, one gate at a time:  QFT^dagger = G_1^dagger ... G_L^dagger *)
applyInverseQFT[psi_, m_Integer, nq_Integer] := Module[{v = psi},
   Do[v = ConjugateTranspose[specToGate[s, nq]] . v, {s, Reverse[qftSpecs[m]]}];
   v];

(* multiply a list of gates (in application order) into one matrix *)
circuitMatrix[gates_List] := Fold[#2 . #1 &, First[gates], Rest[gates]];

qftChecks[] := Module[{u = RandomComplex[{-1 - I, 1 + I}, 16]},
   u = u/Norm[u];
   <|
    "QFT unitary, m=1,2,3 (exact)" -> AllTrue[Range[3], unitaryQ[qftMatrix[#]] &],
    "max|QFT.u - Fourier[u]| (m=4)" -> Max[Abs[N[qftMatrix[4]] . u - Fourier[u]]],
    "max|QFT^dag.u - InverseFourier[u]| (m=4)" ->
     Max[Abs[ConjugateTranspose[N[qftMatrix[4]]] . u - InverseFourier[u]]],
    "max|gate-level QFT - QFT matrix| (m=4)" ->
     Max[Abs[Normal[circuitMatrix[qftGates[4, 4]]] - N[qftMatrix[4]]]],
    "max|columns of Fourier - QFT matrix| (m=3)" ->
     Max[Abs[Transpose[Fourier /@ N[IdentityMatrix[8]]] - N[qftMatrix[3]]]]
    |>];


(* ::Section:: *)
(*4. Circuit visualization*)


(* drawCircuit[wireLabels, moments, opts]
   wireLabels : list, one entry per wire (top = qubit 1); None for no label.
   moments    : list of time steps; each step is a list of ops (a single op is also accepted):
      {"Gate",  label, {qubits}}              box spanning Min..Max of qubits
      {"Gate",  label, {qubits}, width}
      {"CGate", label, {controls}, {targets}} control dots + box on the targets
      {"CGate", label, {controls}, {targets}, width}
      {"Measure", q}                          black meter box; the wire ends here
   "Braces" -> {{qlo, qhi, label}, ...}       register brackets on the left *)
Options[drawCircuit] = {"Braces" -> {}, "GateColor" -> RGBColor[0.74, 0.86, 0.97],
   "ColumnWidth" -> 1.35, "BoxWidth" -> 0.95, "FontSize" -> 15, ImageSize -> 760};

drawCircuit[wireLabels_List, momentsIn_List, OptionsPattern[]] := Module[
  {nq = Length[wireLabels], moments, dx = OptionValue["ColumnWidth"],
   bw = OptionValue["BoxWidth"], fs = OptionValue["FontSize"], col = OptionValue["GateColor"],
   nc, wireEnd, xEnd, wires, lines = {}, boxes = {}, dots = {}, texts = {}, meters = {},
   labels, braces, x, op, lo, hi, w, qs},
  moments = If[StringQ[First[#]], {#}, #] & /@ momentsIn;
  nc = Length[moments];
  xEnd = (nc + 0.7) dx;
  wireEnd = ConstantArray[xEnd, nq];
  Do[
   x = c dx;
   Do[
    Switch[First[op],
     "Gate",
     {lo, hi} = MinMax[op[[3]]]; w = If[Length[op] >= 4, op[[4]], bw];
     AppendTo[boxes, {FaceForm[col], EdgeForm[{Black, AbsoluteThickness[1]}],
       Rectangle[{x - w/2, -hi - 0.33}, {x + w/2, -lo + 0.33}]}];
     AppendTo[texts, Text[Style[op[[2]], fs, Black], {x, -(lo + hi)/2}]],
     "CGate",
     qs = Join[op[[3]], op[[4]]];
     {lo, hi} = MinMax[op[[4]]]; w = If[Length[op] >= 5, op[[5]], bw];
     AppendTo[lines, Line[{{x, -Min[qs]}, {x, -Max[qs]}}]];
     AppendTo[boxes, {FaceForm[col], EdgeForm[{Black, AbsoluteThickness[1]}],
       Rectangle[{x - w/2, -hi - 0.33}, {x + w/2, -lo + 0.33}]}];
     AppendTo[texts, Text[Style[op[[2]], fs, Black], {x, -(lo + hi)/2}]];
     Do[AppendTo[dots, Disk[{x, -cq}, 0.1]], {cq, op[[3]]}],
     "Measure",
     With[{q = op[[2]]},
      wireEnd[[q]] = x;
      AppendTo[meters, {
        {FaceForm[Black], EdgeForm[Black], Rectangle[{x - 0.33, -q - 0.33}, {x + 0.33, -q + 0.33}]},
        {White, AbsoluteThickness[1.5], Circle[{x, -q - 0.15}, 0.22, {0, Pi}],
         Line[{{x, -q - 0.15}, {x + 0.17, -q + 0.2}}]}}]]],
    {op, moments[[c]]}],
   {c, nc}];
  wires = Table[Line[{{0.35, -q}, {wireEnd[[q]], -q}}], {q, nq}];
  labels = Table[If[wireLabels[[q]] === None, Nothing,
     Text[Style[wireLabels[[q]], fs], {0.3, -q}, {1, 0}]], {q, nq}];
  braces = Map[With[{qlo = #[[1]], qhi = #[[2]], bx = -0.45},
      {Line[{{bx + 0.15, -qlo + 0.3}, {bx, -qlo + 0.3}, {bx, -qhi - 0.3}, {bx + 0.15, -qhi - 0.3}}],
       Text[Style[#[[3]], fs], {bx - 0.12, -(qlo + qhi)/2}, {1, 0}]}] &, OptionValue["Braces"]];
  Graphics[{Black, AbsoluteThickness[1.2], wires, lines, boxes, dots, meters, labels, braces, texts},
   PlotRange -> {{-2.6, xEnd + 0.3}, {-nq - 0.7, -0.3}}, ImageSize -> OptionValue[ImageSize]]];

(* labels U, U^2, U^(2^2), ..., U^(2^(m-1)) *)
uPowerLabel[j_Integer, last_: False] := Which[
   TrueQ[last], Superscript["U", Superscript[2, "m-1"]],
   j == 0, "U", j == 1, Superscript["U", 2],
   True, Superscript["U", Superscript[2, j]]];

(* The textbook phase-estimation / order-finding circuit (as in the attached figure):
   top register |0>^{\[CircleTimes]m} with H on each wire; counting qubit j (top = 1) controls U^(2^(j-1));
   QFT^dagger_{2^m} on the counting register; then measurement.  (In this figure the TOP wire
   is the least-significant bit of x; in the simulation below the bottom counting wire is.) *)
qpeTextbookCircuit[m_Integer: 4, nWork_Integer: 3] := Module[{work = Range[m + 1, m + nWork]},
   drawCircuit[Join[Table["|0\[RightAngleBracket]", m], Table[None, nWork]],
    Join[
     {Table[{"Gate", "H", {q}}, {q, m}]},
     Table[{{"CGate", uPowerLabel[j - 1, j == m], {j}, work, 1.2}}, {j, m}],
     {{{"Gate", Subscript[SuperDagger["QFT"], Superscript[2, "m"]], Range[m], 1.35}}},
     {Table[{"Measure", q}, {q, m}]}],
    "Braces" -> {{1, m, Superscript["|0\[RightAngleBracket]", "\[CircleTimes]m"]},
      {m + 1, m + nWork, "|\[Psi]\[RightAngleBracket]"}}]];

(* The circuit that the simulation actually runs for N, base a: counting qubit m-j holds bit j of x
   and controls  U^(2^j): |y> -> |y a^(2^j) mod N>.  Box labels show the multiplier a^(2^j) mod N. *)
shorCircuitDiagram[a_Integer, nN_Integer] := Module[
  {w = Ceiling[Log2[nN]], m, work},
  m = 2 w; work = Range[m + 1, m + w];
  drawCircuit[Join[Table["|0\[RightAngleBracket]", m], Table[None, w]],
   Join[
    {Table[{"Gate", "H", {q}}, {q, m}]},
    Table[{{"CGate", Column[{Superscript["U", Superscript[2, j]],
          Style["\[Times]" <> ToString[PowerMod[a, 2^j, nN]], 11]}, Alignment -> Center],
       {m - j}, work, 1.1}}, {j, 0, m - 1}],
    {{{"Gate", Subscript[SuperDagger["QFT"], ToString[2^m]], Range[m], 1.35}}},
    {Table[{"Measure", q}, {q, m}]}],
   "Braces" -> {{1, m, Superscript["|0\[RightAngleBracket]", "\[CircleTimes]" <> ToString[m]]},
     {m + 1, m + w, "|1\[RightAngleBracket]"}},
   ImageSize -> 1000]];


(* ::Section:: *)
(*5. Shor's algorithm*)


(* ::Subsection:: *)
(*5a. Controlled modular exponentiation as a sparse permutation*)


numWorkQubits[nN_Integer] := Ceiling[Log2[nN]];

(* U_modexp |x>|y> = |x>|y a^x mod N>   for y < N;   |x>|y> unchanged for N <= y < 2^w.
   For GCD[a,N]==1, y -> y a^x mod N is a bijection of {0..N-1}, so this is a permutation
   matrix (one 1 per row and column) and hence unitary. Index of |x>|y> is x 2^w + y. *)
modExpPermutation[a_Integer, nN_Integer, m_Integer, w_Integer] := Module[{dimW = 2^w},
   SparseArray[Flatten[Table[
      With[{ax = PowerMod[a, x, nN]},
       Table[{x dimW + If[y < nN, Mod[y ax, nN], y] + 1, x dimW + y + 1} -> 1., {y, 0, dimW - 1}]],
      {x, 0, 2^m - 1}], 1], {2^(m + w), 2^(m + w)}]];

(* Gate-level piece: counting qubit (m - j) holds bit j of x and controls U^(2^j),
   U^(2^j)|y> = |y a^(2^j) mod N>.  Product over j=0..m-1 reproduces modExpPermutation,
   because a^x = Prod_j (a^(2^j))^(b_j). *)
controlledModMul[a_Integer, nN_Integer, m_Integer, w_Integer, j_Integer] := Module[
   {dimW = 2^w, c = PowerMod[a, 2^j, nN]},
   SparseArray[Flatten[Table[
      {x dimW + If[BitGet[x, j] == 1 && y < nN, Mod[c y, nN], y] + 1, x dimW + y + 1} -> 1.,
      {x, 0, 2^m - 1}, {y, 0, dimW - 1}], 1], {2^(m + w), 2^(m + w)}]];


(* ::Subsection:: *)
(*5b. Order-finding circuit (two engines)*)


(* Measurement probability of the counting register:  P(x) = Sum_y |<x,y|psi>|^2 *)
countingProbabilities[psi_, w_Integer] := Total[Abs[Partition[Normal[psi], 2^w]]^2, {2}];

(* ENGINE "Matrix" (what the proposal describes): every step is a sparse 2^n x 2^n matrix.
     |psi0> = |0>^{\[CircleTimes]m} |1>
     H on each counting qubit       -> (1/Sqrt[M]) Sum_x |x>|1>
     modexp permutation             -> (1/Sqrt[M]) Sum_x |x>|a^x mod N>
     QFT^dagger (gate level) on x   -> peaks at x ~ k M / r
   "ModExp" -> "Single" uses one permutation; "Gates" uses the m controlled-U^(2^j). *)
Options[orderFindingMatrix] = {"ModExp" -> "Single"};
orderFindingMatrix[a_Integer, nN_Integer, OptionsPattern[]] := Module[
  {w = numWorkQubits[nN], m, nq, psi},
  m = 2 w; nq = m + w;
  psi = Normal[N[basisKet[Join[ConstantArray[0, m], IntegerDigits[1, 2, w]]]]];
  Do[psi = N[embed[HGate, k, nq]] . psi, {k, m}];
  If[OptionValue["ModExp"] === "Gates",
   Do[psi = controlledModMul[a, nN, m, w, j] . psi, {j, 0, m - 1}],
   psi = modExpPermutation[a, nN, m, w] . psi];
  psi = applyInverseQFT[psi, m, nq];
  countingProbabilities[psi, w]];

(* ENGINE "Fast" (smarter variant, NOT the matrix method): store psi as an M x 2^w array
   amp[[x+1, y+1]] and act on it directly.
     H layer   : amp[[All, 2]] = 1/Sqrt[M]
     modexp    : permute the y-index of row x:  y -> y a^x mod N   (no matrix is built)
     QFT^dagger: InverseFourier down each column (acts on x only; exactly QFT^dagger \[CircleTimes] 1)
   Memory 16 * 2^(m+w) bytes, time ~ 2^(m+w) log M. *)
orderFindingFast[a_Integer, nN_Integer] := Module[
  {w = numWorkQubits[nN], m, dimM, dimW, amp},
  m = 2 w; dimM = 2^m; dimW = 2^w;
  amp = ConstantArray[0. + 0. I, {dimM, dimW}];
  amp[[All, 2]] = 1/Sqrt[N[dimM]];
  amp = Table[
    With[{ax = PowerMod[a, x, nN], row = amp[[x + 1]]},
     Module[{new = ConstantArray[0. + 0. I, dimW]},
      new[[Join[Mod[Range[0, nN - 1] ax, nN], Range[nN, dimW - 1]] + 1]] = row;
      new]],
    {x, 0, dimM - 1}];
  amp = Transpose[InverseFourier /@ Transpose[amp]];
  Total[Abs[amp]^2, {2}]];

orderFindingProbabilities[a_, nN_, engine_: "Fast"] :=
  If[engine === "Matrix", orderFindingMatrix[a, nN], orderFindingFast[a, nN]];

(* Ideal peak condition: P(x) is large only when  x/M \[TildeTilde] k/r  (k = 0..r-1),
   exactly  P(x) = (1/r) for x = k M/r  when r divides M. *)


(* ::Subsection:: *)
(*5c. Measurement and classical post-processing*)


sampleOutcomes[probs_List, shots_Integer] := RandomChoice[probs -> Range[0, Length[probs] - 1], shots];

(* continued fractions: x/M \[TildeTilde] k/r ; try each convergent denominator q < N, keep the first with a^q \[Congruent] 1 *)
periodFromMeasurement[x_Integer, m_Integer, a_Integer, nN_Integer] := Module[{dens},
   dens = Select[DeleteDuplicates[Denominator /@ Convergents[x/2^m]], # < nN &];
   SelectFirst[dens, PowerMod[a, #, nN] == 1 &, $Failed]];

(* given a period r: factors GCD[a^(r/2) \[PlusMinus] 1, N] (or the failure reason) *)
factorsFromPeriod[a_, r_, nN_] := Module[{h, f},
   Which[
    r === $Failed, {"Fail", "no period from this x"},
    OddQ[r], {"Fail", "odd r"},
    (h = PowerMod[a, r/2, nN]) == nN - 1, {"Fail", "a^(r/2) = -1 mod N"},
    True,
    f = Select[{GCD[h - 1, nN], GCD[h + 1, nN]}, 1 < # < nN &];
    If[f === {}, {"Fail", "trivial gcd"}, {"OK", Union[f]}]]];

(* order of a mod N by brute force (reference value only) *)
classicalOrder[a_, nN_] := MultiplicativeOrder[a, nN];


(* ::Subsection:: *)
(*5d. Full Shor driver with retries*)


Options[shorFactor] = {"Engine" -> "Fast", "MaxTries" -> 20, "Verbose" -> True, "Bases" -> Automatic};
shorFactor[nN_Integer, OptionsPattern[]] := Module[
  {w, m, log = {}, a, g, probs, x, r, res, pw, bases},
  If[PrimeQ[nN], Return[<|"N" -> nN, "Factors" -> {nN}, "Method" -> "N is prime"|>]];
  If[EvenQ[nN], Return[<|"N" -> nN, "Factors" -> {2, nN/2},
     "Method" -> "classical preprocessing: N is even"|>]];
  pw = SelectFirst[Range[Floor[Log2[nN]], 2, -1], IntegerQ[Surd[nN, #]] &, None];
  If[pw =!= None, Return[<|"N" -> nN, "Factors" -> {Surd[nN, pw], nN/Surd[nN, pw]},
     "Method" -> "classical preprocessing: perfect power"|>]];
  w = numWorkQubits[nN]; m = 2 w;
  bases = OptionValue["Bases"];
  Catch[
   Do[
    a = If[bases === Automatic, RandomInteger[{2, nN - 1}], bases[[Mod[t - 1, Length[bases]] + 1]]];
    g = GCD[a, nN];
    If[g > 1,
     AppendTo[log, <|"try" -> t, "a" -> a, "result" -> "lucky: GCD[a,N] = " <> ToString[g]|>];
     Throw[<|"N" -> nN, "Factors" -> Sort[{g, nN/g}], "Method" -> "lucky gcd (no quantum step)",
       "Tries" -> log|>]];
    probs = orderFindingProbabilities[a, nN, OptionValue["Engine"]];
    x = First[sampleOutcomes[probs, 1]];
    r = periodFromMeasurement[x, m, a, nN];
    res = factorsFromPeriod[a, r, nN];
    AppendTo[log, <|"try" -> t, "a" -> a, "x" -> x, "x/M" -> x/2^m, "r" -> r,
      "result" -> res[[2]]|>];
    If[OptionValue["Verbose"], Print[Last[log]]];
    If[res[[1]] == "OK",
     Throw[<|"N" -> nN, "Factors" -> Sort[{res[[2, 1]], nN/res[[2, 1]]}],
       "Method" -> "quantum order finding", "Qubits" -> m + w, "Tries" -> log|>]],
    {t, OptionValue["MaxTries"]}];
   <|"N" -> nN, "Factors" -> $Failed, "Tries" -> log|>]];

(* recurse until every factor is prime: 30 -> {2, 15} (classical) -> {2, 3, 5} (quantum on 15) *)
factorCompletely[nN_Integer, opts : OptionsPattern[shorFactor]] := Module[{res},
   If[nN == 1, Return[{}]];
   If[PrimeQ[nN], Return[{nN}]];
   res = shorFactor[nN, opts];
   If[res["Factors"] === $Failed, Return[$Failed]];
   Sort[Join @@ (factorCompletely[#, opts] & /@ res["Factors"])]];


(* ::Subsection:: *)
(*5e. Statistics and histograms*)


(* per-shot success: fraction of single measurements that already yield a nontrivial factor *)
perShotSuccess[a_, nN_, shots_Integer: 2000, engine_: "Fast"] := Module[
  {w = numWorkQubits[nN], m, probs, xs},
  m = 2 w; probs = orderFindingProbabilities[a, nN, engine];
  xs = sampleOutcomes[probs, shots];
  N[Count[xs, x_ /; factorsFromPeriod[a, periodFromMeasurement[x, m, a, nN], nN][[1]] == "OK"]/shots]];

successTable[nN_, shots_: 2000] := Table[
   With[{r = classicalOrder[a, nN]},
    {a, r, If[EvenQ[r] && PowerMod[a, r/2, nN] != nN - 1, "usable", "bad a"],
     perShotSuccess[a, nN, shots]}],
   {a, Select[Range[2, nN - 1], CoprimeQ[#, nN] &]}];

outcomeHistogram[a_, nN_, shots_: 4000, engine_: "Fast"] := Module[
  {w = numWorkQubits[nN], m, dimM, probs, xs, r},
  m = 2 w; dimM = 2^m; r = classicalOrder[a, nN];
  probs = orderFindingProbabilities[a, nN, engine];
  xs = sampleOutcomes[probs, shots];
  Column[{
    ListPlot[probs, DataRange -> {0, dimM - 1}, Filling -> Axis, PlotRange -> All, Joined -> False,
     PlotStyle -> PointSize[Small],
     GridLines -> {Table[k dimM/r, {k, 0, r - 1}], None}, GridLinesStyle -> Directive[Red, Dashed],
     Frame -> True, FrameLabel -> {"counting register x", "P(x)"},
     PlotLabel -> Row[{"Exact P(x), N=", nN, ", a=", a, ", r=", r, "   (red: x = k 2^", m, "/r)"}],
     ImageSize -> 650],
    Histogram[xs, {-0.5, dimM - 0.5, Max[1, dimM/256]}, Frame -> True,
     FrameLabel -> {"measured x", "counts"}, PlotLabel -> Row[{shots, " sampled shots"}],
     ImageSize -> 650]}]];


(* ::Subsection:: *)
(*5f. Optional stretch goal: random phase noise*)


(* before QFT^dagger, each counting qubit k gets a random Rz-type kick e^{i eps_k b_k},
   eps_k ~ Normal(0, sigma); returns the per-shot success averaged over noise draws *)
noisySuccess[a_, nN_, sigma_, draws_: 50] := Module[
  {w = numWorkQubits[nN], m, dimM, dimW, bits, base, s = 0.},
  m = 2 w; dimM = 2^m; dimW = 2^w;
  bits = Table[IntegerDigits[x, 2, m], {x, 0, dimM - 1}];
  base = Table[PowerMod[a, x, nN] + 1, {x, 0, dimM - 1}];
  Do[
   With[{eps = If[sigma == 0, ConstantArray[0., m], RandomVariate[NormalDistribution[0, sigma], m]]},
    Module[{amp = ConstantArray[0. + 0. I, {dimM, dimW}], probs},
     Do[amp[[x + 1, base[[x + 1]]]] = Exp[I bits[[x + 1]] . eps]/Sqrt[N[dimM]], {x, 0, dimM - 1}];
     amp = Transpose[InverseFourier /@ Transpose[amp]];
     probs = Total[Abs[amp]^2, {2}];
     s += Total[probs Table[
         Boole[factorsFromPeriod[a, periodFromMeasurement[x, m, a, nN], nN][[1]] == "OK"],
         {x, 0, dimM - 1}]]]],
   {draws}];
  s/draws];


(* ::Section:: *)
(*6. Scaling*)


trialDivision[nN_Integer] := Module[{d = 2}, While[Mod[nN, d] != 0, d++]; d];

(* qubits = 3 Ceiling[Log2[N]];  state = 2^qubits complex doubles = 16 * 2^qubits bytes *)
scalingRow[nN_Integer, a_Integer, engine_String] := Module[{w = numWorkQubits[nN], t, mem},
   {t, mem} = AbsoluteTiming[MaxMemoryUsed[orderFindingProbabilities[a, nN, engine]]];
   {nN, 3 w, engine, t, N[16 2^(3 w)/2^20], N[mem/2^20],
    First[AbsoluteTiming[Do[trialDivision[nN], {1000}]]]/1000}];

scalingTable[cases_List, engine_String, maxSeconds_: 120] := Module[{rows = {}, row},
   Catch[Do[
     row = scalingRow[c[[1]], c[[2]], engine];
     AppendTo[rows, row];
     If[row[[4]] > maxSeconds, Throw[Null]],
     {c, cases}]];
   TableForm[rows, TableHeadings -> {None,
      {"N", "qubits", "engine", "sim time (s)", "state (MB)", "peak mem (MB)", "trial div (s)"}}]];


(* ::Section:: *)
(*7. Optional: Wolfram Quantum Framework (built-in paclet, Mathematica 13.1+/14)*)


(* Not used above. If you want to cross-check with Wolfram's own quantum tools:
     PacletInstall["Wolfram/QuantumFramework"];
     Needs["Wolfram`QuantumFramework`"];
     QuantumCircuitOperator[{"H" -> 1, "CNOT" -> {1, 2}}]["Diagram"]   (* Bell circuit *)
     QuantumCircuitOperator[{"Fourier", 3}]["Diagram"]                 (* 3-qubit QFT *)
   (Operator names follow the paclet documentation; untested here, check the docs for your version.) *)


(* ::Section:: *)
(*8. Run everything*)


$shorDir = If[StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName],
   Quiet[Check[NotebookDirectory[], Directory[]]]];
SeedRandom[2026];

Print["Gate checks: ", gateChecks[]];
Print["Helper checks: ", helperChecks[]];
Print["QFT checks: ", qftChecks[]];

(* modexp: product of the m controlled-U^(2^j) equals the single permutation (N = 15, a = 7) *)
Print["controlled-U^(2^j) product == modexp permutation: ",
  With[{m = 8, w = 4}, Normal[Fold[#2 . #1 &, controlledModMul[7, 15, m, w, 0],
      Table[controlledModMul[7, 15, m, w, j], {j, 1, m - 1}]]] == Normal[modExpPermutation[7, 15, m, w]]]];
Print["Matrix engine == Fast engine (N=15, a=7): max diff = ",
  Max[Abs[orderFindingMatrix[7, 15] - orderFindingFast[7, 15]]]];

Export[FileNameJoin[{$shorDir, "qpe_circuit_textbook.png"}], qpeTextbookCircuit[4, 3], ImageResolution -> 150];
Export[FileNameJoin[{$shorDir, "shor15_circuit.png"}], shorCircuitDiagram[7, 15], ImageResolution -> 150];

(* N = 15  (a random a often hits GCD[a,15] > 1 and never needs the quantum step,
   so we also force the quantum path with a = 7) *)
Print["N=15: ", shorFactor[15]];
Print["N=15, forced a=7: ", shorFactor[15, "Bases" -> {7}]];
Print["N=15 per-shot success by base a {a, r, usable?, success}: ", successTable[15]];
Export[FileNameJoin[{$shorDir, "hist_N15_a7.png"}], outcomeHistogram[7, 15]];

(* N = 21 *)
Print["N=21: ", shorFactor[21]];
Print["N=21, forced a=2: ", shorFactor[21, "Bases" -> {2}]];
Print["N=21 per-shot success by base a: ", successTable[21, 1000]];
Export[FileNameJoin[{$shorDir, "hist_N21_a2.png"}], outcomeHistogram[2, 21]];

(* N = 30: even, so the textbook preprocessing removes 2 classically; quantum part runs on 15 *)
Print["N=30 (Shor's preprocessing): ", shorFactor[30]];
Print["N=30 fully factored: ", factorCompletely[30]];
(* forcing order finding on 30 itself with a coprime base, a = 7 (r = 4): 15 qubits *)
Print["N=30 forced, a=7: per-shot success = ", perShotSuccess[7, 30], ";  factors from r=4: ",
  factorsFromPeriod[7, 4, 30]];
Export[FileNameJoin[{$shorDir, "hist_N30_a7.png"}], outcomeHistogram[7, 30]];

(* stretch: N = 35 *)
Print["N=35, forced a=2: ", shorFactor[35, "Bases" -> {2}]];
Export[FileNameJoin[{$shorDir, "hist_N35_a2.png"}], outcomeHistogram[2, 35]];

(* stretch: phase noise, N = 15, a = 7 *)
Print["noise sigma -> success: ", Table[sigma -> noisySuccess[7, 15, sigma], {sigma, {0, 0.1, 0.3, 0.5, 1., 2.}}]];

(* scaling: {N, a}; qubits 12, 15, 18, 21, 24 (27 qubits = 2 GB for the state alone).
   The Matrix engine at 24 qubits took ~6 min in the Python test; it stops after the first case over 120 s. *)
Print[scalingTable[{{15, 7}, {21, 2}, {35, 2}, {77, 2}, {143, 2}}, "Matrix", 120]];
Print[scalingTable[{{15, 7}, {21, 2}, {35, 2}, {77, 2}, {143, 2}}, "Fast", 120]];
