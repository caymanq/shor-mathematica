
(* ---- Mathics3-only shims for built-ins Mathics3 lacks (NOT part of the notebook) ---- *)
Unprotect[PowerMod]; PowerMod[a_Integer,0,n_Integer]:=Mod[1,n]; PowerMod[a_Integer,l_List,n_Integer]:=PowerMod[a,#,n]&/@l; Protect[PowerMod];
Convergents[x_]:=Module[{cf=ContinuedFraction[x]},Table[FromContinuedFraction[Take[cf,j]],{j,1,Length[cf]}]];
invF[q_]:=Module[{r=Range[0,q-1],ph,cr,sr},ph=N[2 Pi Outer[Times,r,r]/q];cr=Cos[ph];sr=Sin[ph];(cr-I sr)/Sqrt[N[q]]];
InverseFourier[v_List]:=invF[Length[v]].v;
dense[x_]:=If[Head[x]===SparseArray,Normal[x],x];
DenseMatrix[x_]:=If[MemberQ[{KroneckerProduct,Plus,Dot},Head[x]],If[Head[x]===Plus,Plus@@(DenseMatrix/@{x}),If[Head[x]===Dot,Dot@@(DenseMatrix/@{x}),KroneckerProduct@@(dense/@List@@x)]],dense[x]];
Unprotect[KroneckerProduct,Dot,RandomChoice];
KroneckerProduct[a___]/;MemberQ[{a},_SparseArray]:=KroneckerProduct@@(dense/@{a});
Dot[a___]/;MemberQ[{a},_SparseArray]:=Dot@@(dense/@{a});
RandomChoice[l_List]/;FreeQ[l,Rule]:=l[[RandomInteger[{1,Length[l]}]]];
Protect[KroneckerProduct,Dot,RandomChoice];
ArrayReshape[l_List,{a_,b_}]:=Partition[Flatten[l],b];
Unitize[l_List]:=Map[If[#==0,0,1]&,l];
MultiplicativeOrder[a_,n_]:=Module[{r=1},While[PowerMod[a,r,n]!=1,r++];r];
(* ===== notebook cell 0 ===== *)
(*defined quantum states*)
Ket0={1,0};
Ket1={0,1};

KetPlus=(Ket0+Ket1)/Sqrt[2];
KetMinus=(Ket0-Ket1)/Sqrt[2];

Qubit[alpha_,beta_]:=Normalize[{alpha,beta}];

(*basic quantum gates:*)

(*Pauli matricies*)
IGate[]:=IdentityMatrix[2];

XGate[]:={{0,1},{1,0}};

YGate[]:={{0,-I},{I,0}};

ZGate[]:={{1,0},{0,-1}};

(*Hadamard*)
HGate[]:=1/Sqrt[2] {{1,1},{1,-1}};

(*Phase gates (necessary for QFT)*)
PhaseGate[theta_]:={{1,0},{0,Exp[I theta]}};

SGate[]:=PhaseGate[Pi/2];

TGate[]:=PhaseGate[Pi/4];

RkGate[k_]:=PhaseGate[2 Pi/2^k];

(*Rotation gates (good for general quantum computation)*)
RXGate[theta_]:=MatrixExp[-I theta XGate[]/2];

RYGate[theta_]:=MatrixExp[-I theta YGate[]/2];

RZGate[theta_]:=MatrixExp[-I theta ZGate[]/2];

(*Multi qubit gates*)
CNOTGate[]:={{1,0,0,0},{0,1,0,0},{0,0,0,1},{0,0,1,0}};

(*general control gate (QFT)*)
P0=Outer[Times,Ket0,Conjugate[Ket0]];

P1=Outer[Times,Ket1,Conjugate[Ket1]];

ControlledGate[U_]:=KroneckerProduct[P0,IdentityMatrix[Length[U]]]+KroneckerProduct[P1,U];

(*SWAP*)
SWAPGate[]:={{1,0,0,0},{0,0,1,0},{0,1,0,0},{0,0,0,1}};

(*Constructing a quantum register (generate arbitrary basis states)*)
BasisKet[bits_List]:=UnitVector[2^Length[bits],FromDigits[bits,2]+1];

ZeroRegister[n_Integer]:=UnitVector[2^n,1];

IntegerKet[x_Integer,n_Integer]:=UnitVector[2^n,x+1];

(*to apply a control gate to any two qubits (assuming control and target are distinct and valid indicies)*)
ControlledQubitGate[U_,control_,target_,n_]:=Module[{term0,term1},term0=KroneckerProduct@@Table[If[j==control,P0,IGate[]],{j,1,n}];
term1=KroneckerProduct@@Table[Which[j==control,P1,j==target,U,True,IGate[]],{j,1,n}];
term0+term1];

SingleQubitGate[U_,target_,n_]:=KroneckerProduct@@Table[If[j==target,U,IGate[]],{j,1,n}];

(*Quantum measurement (very important)*)
MeasurementProbabilities[psi_]:=Abs[psi]^2;

MeasureRegister[psi_]:=RandomChoice[N[MeasurementProbabilities[psi]]->Range[0,Length[psi]-1]];

(*Measurement as a binary string*)MeasureBits[psi_]:=IntegerDigits[MeasureRegister[psi],2,Log2[Length[psi]]];

(*Test*)
psi=ZeroRegister[2];

psi=SingleQubitGate[HGate[],1,2].psi;

psi=ControlledQubitGate[XGate[],1,2,2].psi;

Simplify[psi]

MeasurementProbabilities[psi]

UnitaryGateQ[U_]:=TrueQ[FullSimplify[ConjugateTranspose[U].U==IdentityMatrix[Length[U]]]];

UnitaryGateQ[HGate[]]

UnitaryGateQ[CNOTGate[]]


(*count qubits in a counting register*)
RegisterSizes[num_Integer]/;num>1:={Ceiling[Log2[num^2]],Ceiling[Log2[num]]};

(* ===== notebook cell 1 ===== *)
(*quantum modular exponentiation register*)
InitializeModularRegister[m_Integer,n_Integer]:=KroneckerProduct[ZeroRegister[m],IntegerKet[1,n]];

UniformRegister[m_Integer]:=ConstantArray[1/Sqrt[2^m],2^m];

PrepareModularRegister[m_Integer,n_Integer]:=KroneckerProduct[UniformRegister[m],IntegerKet[1,n]];

ModularMultiplicationGate[a_Integer,num_Integer,n_Integer]:=Module[{dim=2^n,image},
If[num<2||dim<num||GCD[a,num]!=1,Return[$Failed]];
image=Table[If[y<num,Mod[a y,num],y],{y,0,dim-1}];
SparseArray[Table[{image[[y+1]]+1,y+1}->1,{y,0,dim-1}],{dim,dim}]];


(* ===== notebook cell 2 ===== *)
(*now let us construct a general quantum modular exponentiation gate*)
ModularExponentiationGate[a_Integer,num_Integer,m_Integer,n_Integer]:=Module[{id,controlledPower},
If[ModularMultiplicationGate[a,num,n]===$Failed,Return[$Failed]];
id[d_]:=IdentityMatrix[d];
controlledPower[j_]:=KroneckerProduct[id[2^(j-1)],SparseArray[P0],id[2^(m-j)],id[2^n]]+KroneckerProduct[id[2^(j-1)],SparseArray[P1],id[2^(m-j)],ModularMultiplicationGate[PowerMod[a,2^(m-j),num],num,n]];
Dot@@Table[controlledPower[j],{j,1,m}]];

(* ===== notebook cell 3 ===== *)
(*for the general function*)
ModularExponentiationRegister[a_Integer,num_Integer,m_Integer,n_Integer]:=Module[{u,psi},u=ModularExponentiationGate[a,num,m,n];
If[u===$Failed,Return[$Failed]];
psi=PrepareModularRegister[m,n];
u.psi];

(*now let us construct our QFT functions *)

(*analytical QFT function using the QFT matrix*)
QFTGate[n_Integer?Positive]:=Module[{q=2^n},Table[Exp[2 Pi I k x/q]/Sqrt[q],{k,0,q-1},{x,0,q-1}]];


(* ===== notebook cell 4 ===== *)
(* inverse analytical QFT*)
InverseQFTGate[n_Integer?Positive]:=ConjugateTranspose[QFTGate[n]];

(*to apply QFT to an arbitrary quantum state *)
ApplyQFT[psi_?VectorQ]:=Module[{n=Log2[Length[psi]]},If[!IntegerQ[n]||n<1,Return[$Failed]];
QFTGate[n].psi];

ApplyInverseQFT[psi_?VectorQ]:=Module[{n=Log2[Length[psi]]},If[!IntegerQ[n]||n<1,Return[$Failed]];
InverseQFTGate[n].psi];

ApplyRegisterInverseQFT[psi_?VectorQ,m_Integer,n_Integer]:=Module[{amplitudes},If[Length[psi]!=2^(m+n),Return[$Failed]];
amplitudes=ArrayReshape[Normal[psi],{2^m,2^n}];
Flatten[If[MatrixQ[amplitudes,InexactNumberQ],Transpose[InverseFourier/@Transpose[amplitudes]],InverseQFTGate[m].amplitudes]]];

(* ===== notebook cell 5 ===== *)
(*Controlled phase rotation between arbitrary qubits*)ControlledPhaseQubitGate[theta_,control_,target_,n_]:=ControlledQubitGate[PhaseGate[theta],control,target,n];

(*Controlled Rk rotation*)

ControlledRkQubitGate[k_,control_,target_,n_]:=ControlledPhaseQubitGate[2 Pi/2^k,control,target,n];


(* ===== notebook cell 6 ===== *)
(*Quantum measurement and period recovery*)

(*Counting register measurement probabilities*)
CountingRegisterProbabilities[psi_,m_,n_]:=Module[{amplitudes},If[Length[psi]!=2^(m+n),Return[$Failed]];
amplitudes=ArrayReshape[psi,{2^m,2^n}];
Total/@(Abs[amplitudes]^2)];

(*Measure only the counting register*)
MeasureCountingRegister[psi_,m_,n_]:=Module[{probabilities},probabilities=CountingRegisterProbabilities[psi,m,n];
If[probabilities===$Failed,Return[$Failed]];
RandomChoice[N[probabilities]->Range[0,2^m-1]]];

(* ===== notebook cell 10 ===== *)
(*Collapse the state after measuring k*)CollapseCountingRegister[psi_,k_,m_,n_]:=Module[{amplitudes,collapsed,probability},If[Length[psi]!=2^(m+n)||!IntegerQ[k]||k<0||k>=2^m,Return[$Failed]];
amplitudes=ArrayReshape[psi,{2^m,2^n}];
probability=Total[Abs[amplitudes[[k+1]]]^2];
If[TrueQ[probability==0],Return[$Failed]];
collapsed=ConstantArray[0,{2^m,2^n}];
collapsed[[k+1]]=amplitudes[[k+1]]/Sqrt[probability];
Flatten[collapsed]];

(* ===== notebook cell 11 ===== *)
(*Extract potential periods*)
PeriodCandidates[k_Integer,m_Integer,num_Integer]:=Module[{q,fraction,convergents,candidates},q=2^m;
If[k<=0||k>=q,Return[{}]];
fraction=k/q;
convergents=Convergents[fraction];
candidates=Denominator/@convergents;
DeleteDuplicates[Select[candidates,1<#<num&]]];

(*Verify a candidate period*)
ValidPeriodQ[a_Integer,num_Integer,r_Integer]:=r>0&&PowerMod[a,r,num]==1;

(*Reduce a valid return exponent to its minimum*)
ReducePeriod[a_Integer,num_Integer,r_Integer]:=Module[{period=r,primes},If[!ValidPeriodQ[a,num,r],Return[$Failed]];
primes=First/@FactorInteger[r];
Do[While[Mod[period,p]==0&&PowerMod[a,period/p,num]==1,period=period/p],{p,primes}];
period];

(*Recover period from a quantum measurement*)
RecoverPeriod[k_Integer,m_Integer,a_Integer,num_Integer]:=Module[{candidates,valid},candidates=PeriodCandidates[k,m,num];
valid=Select[candidates,ValidPeriodQ[a,num,#]&];
If[valid=={},Return[$Failed]];
ReducePeriod[a,num,Min[valid]]];

(*Recover period from multiple measurements*)RecoverPeriodMultiple[measurements_List,m_Integer,a_Integer,num_Integer]:=Module[{candidates={1},new,valid},Do[new=PeriodCandidates[k,m,num];
candidates=DeleteDuplicates[Join[candidates,new,Flatten[Outer[LCM,candidates,new]]]];
candidates=Select[candidates,#<num&],{k,measurements}];
valid=Select[candidates,ValidPeriodQ[a,num,#]&];
If[valid=={},Return[$Failed]];
ReducePeriod[a,num,Min[valid]]];


(*Prime factorization using GCD (Euclids Algorithm)*)

(*Euclid's algorithm:recursive implementation*)
EuclideanGCD[a_Integer,0]:=Abs[a];
EuclideanGCD[a_Integer,b_Integer]:=EuclideanGCD[b,Mod[a,b]];

(*Euclid's algorithm:iterative implementation*)
EuclideanGCDIterative[a_Integer,b_Integer]:=Module[{x=Abs[a],y=Abs[b],remainder},While[y!=0,remainder=Mod[x,y];
x=y;
y=remainder;];
x];

(*Euclidean algorithm with intermediate steps*)
EuclideanGCDSteps[a_Integer,b_Integer]:=Module[{x=Abs[a],y=Abs[b],quotient,remainder},While[y!=0,quotient=Quotient[x,y];
remainder=Mod[x,y];
Print[x," = ",quotient," (",y,") + ",remainder];
x=y;
y=remainder;];
Print["GCD = ",x];
x];

(* ===== notebook cell 12 ===== *)


(*Extract factors using the recovered quantum period*)
FactorsFromPeriod[a_Integer,num_Integer,r_Integer]:=Module[{x,p,q},
(*Validate input*)
If[!(1<a<num)||r<=0||EuclideanGCD[a,num]!=1,Return[$Failed]];
(*Verify the recovered period*)
If[PowerMod[a,r,num]!=1,Return[$Failed]];
(*Period must be even*)
If[OddQ[r],Return[$Failed]];
(*Calculate a^(r/2) mod N*)
x=PowerMod[a,r/2,num];
(*Reject trivial square roots of unity*)
If[x==1||x==num-1,Return[$Failed]];
(*Calculate factors using Euclid's algorithm*)
p=EuclideanGCD[x-1,num];
q=EuclideanGCD[x+1,num];
(*Verify nontrivial factors*)
If[1<p<num&&1<q<num,Sort[{p,q}],$Failed]];

$ShorMaxQubits=24;

ClassicalPreprocessing[num_Integer]:=Module[{powers,b},If[num<2,Return[$Failed]];
If[PrimeQ[num],Return[{num}]];
If[EvenQ[num],Return[Sort[{2,num/2}]]];
powers=Select[Range[Floor[Log2[num]],2,-1],Floor[num^(1/#)]^#==num&];
If[powers!={},b=num^(1/First[powers]);Return[Sort[{b,num/b}]]];
$Failed];

QuantumPeriodFindingFast[a_Integer,num_Integer,maxShots_Integer,verbose_:True]:=Module[{m,n,q,values,probabilities,column,shots},{m,n}=RegisterSizes[num];
If[m+n>$ShorMaxQubits,m=$ShorMaxQubits-n;If[verbose,Print["Warning: ",Total[RegisterSizes[num]]," qubits exceeds $ShorMaxQubits = ",$ShorMaxQubits,", using ",m," counting qubits (lower success per shot)."]]];
If[m<n,If[verbose,Print["N is too large to simulate with $ShorMaxQubits = ",$ShorMaxQubits,". Increase $ShorMaxQubits (memory and time grow as 2^qubits)."]];Return[$Failed]];
q=2^m;
values=PowerMod[a,Range[0,q-1],num];
probabilities=ConstantArray[0.,q];
Do[column=N[1-Unitize[values-y]]/Sqrt[N[q]];
probabilities=probabilities+Abs[InverseFourier[column]]^2,{y,Union[values]}];
shots=RandomChoice[probabilities->Range[0,q-1],maxShots];
If[verbose,Print["Counting qubits: ",m,", work qubits: ",n];
Print["Measured integers: ",shots]];
RecoverPeriodMultiple[shots,m,a,num]];

(* ===== notebook cell 13 ===== *)


(*.Complete automated Shor's algorithm*)
ShorAlgorithm[num_Integer,maxAttempts_Integer:10,maxShots_Integer:20,verbose_:True]:=Module[{a,r,d,x,p,q,classicalFactors,attemptedBases={},availableBases,attempt,result},
(*Validate input*)
If[num<2||maxAttempts<1||maxShots<1,Print["Invalid input."];
Return[$Failed]];
If[verbose,Print["================================"];
Print["SHOR'S ALGORITHM"];
Print["Number to factor: ",num];
Print["================================"];];

(* Classical preprocessing *)
classicalFactors=ClassicalPreprocessing[num];
If[classicalFactors=!=$Failed,If[verbose,Print["Classical preprocessing result: ",classicalFactors]];
Return[classicalFactors]];

(* repeat factorization *)
result=Catch[Do[(*Select a random unused base*)availableBases=Complement[Range[2,num-1],attemptedBases];
If[availableBases=={},Break[]];
a=RandomChoice[availableBases];
AppendTo[attemptedBases,a];
If[verbose,Print["----------------------------"];
Print["Attempt: ",attempt];
Print["Selected base: ",a];];

(* Euclidian Algorithm *)
d=EuclideanGCD[a,num];
If[verbose,Print["GCD(a,N): ",d]];
If[1<d<num,If[verbose,Print["Classical factor found!"];
Print[num," = ",d," * ",num/d];];
Throw[Sort[{d,num/d}]]];

(* Quantum Period finding*)
If[verbose,Print["Beginning quantum period finding."]];
r=QuantumPeriodFindingFast[a,num,maxShots,verbose];
If[r===$Failed,If[verbose,Print["Period recovery failed."]];
Continue[]];

(*Verify period*)
If[PowerMod[a,r,num]!=1,If[verbose,Print["Invalid recovered period."]];
Continue[]];
(*Reject odd periods*)
If[OddQ[r],If[verbose,Print["Period is odd. Trying another base."]];
Continue[]];

(* Classiscal Factor extraction *)
x=PowerMod[a,r/2,num];
If[verbose,Print["Recovered period: ",r];
Print["r/2 = ",r/2];
Print["a^(r/2) mod N = ",x];];

(*Reject trivial roots*)
If[x==1||x==num-1,If[verbose,Print["Trivial modular root."]];
Continue[]];

(*Euclid's algorithm*)
p=EuclideanGCD[x-1,num];
q=EuclideanGCD[x+1,num];
If[verbose,Print["GCD(a^(r/2)-1,N) = ",p];
Print["GCD(a^(r/2)+1,N) = ",q];];

(*Select a nontrivial divisor*)
d=Which[1<p<num,p,1<q<num,q,True,$Failed];

(*Successful factorization*)
If[d=!=$Failed,If[verbose,Print["================================"];
Print["FACTORIZATION SUCCESSFUL"];
Print[num," = ",d," * ",num/d];
Print["Factors: ",Sort[{d,num/d}]];
Print["================================"];];
Throw[Sort[{d,num/d}]]],{attempt,1,maxAttempts}]];
If[result=!=Null,Return[result]];

(*No successful factorization*)
If[verbose,Print["================================"];
Print["Factorization unsuccessful."];
Print["Increase maxAttempts or maxShots."];
Print["================================"];];
$Failed];

ShorAlgorithm[num_/;!IntegerQ[num],___]:=(Print["Invalid input: enter an integer N > 1."];$Failed);

ShorFactorComplete[num_Integer,verbose_:False]:=Module[{split,parts},If[num<2,Return[{}]];
split=ShorAlgorithm[num,10,20,verbose];
If[split===$Failed,Return[$Failed]];
If[Length[split]==1,Return[split]];
parts=ShorFactorComplete[#,verbose]&/@split;
If[MemberQ[parts,$Failed],Return[$Failed]];
Sort[Flatten[parts]]];
ShorFactorComplete[num_/;!IntegerQ[num],___]:=(Print["Invalid input: enter an integer N > 1."];$Failed);

