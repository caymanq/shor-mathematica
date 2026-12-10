Get["/workspace/shor-nb/mathics_check/shor_linear_for_mathics.m"];
$ShorMaxQubits = 10;  (* Mathics3 is too slow for the full 12-14 qubit registers; this exercises the reduced-register branch *)
SeedRandom[1]; Print["QuantumPeriodFindingFast[7,15,10] -> ", QuantumPeriodFindingFast[7,15,10,True]];
SeedRandom[2]; Print["QuantumPeriodFindingFast[2,21,10] -> ", QuantumPeriodFindingFast[2,21,10,True]];
Do[SeedRandom[s]; Print["ShorAlgorithm[", nn, ", seed ", s, "] -> ", ShorAlgorithm[nn,10,20,False]], {nn,{15,21}}, {s,1,5}];
SeedRandom[3]; Print["verbose run:"]; Print[ShorAlgorithm[15]];
SeedRandom[5]; Print["ShorFactorComplete: ", Table[{k, ShorFactorComplete[k]}, {k, {60,30,27,15,1}}]];
