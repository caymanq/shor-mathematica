Get["/workspace/shor-nb/mathics_check/shor_linear_for_mathics.m"];
Print["PeriodCandidates[192,8,15] = ", PeriodCandidates[192,8,15], "; RecoverPeriod[192,8,7,15] = ", RecoverPeriod[192,8,7,15], "; RecoverPeriod[128,8,7,15] = ", RecoverPeriod[128,8,7,15], "; RecoverPeriod[0,8,7,15] = ", RecoverPeriod[0,8,7,15]];
Print["RecoverPeriodMultiple[{128,64},8,7,15] = ", RecoverPeriodMultiple[{128,64},8,7,15]];
Print["ReducePeriod[7,15,8] = ", ReducePeriod[7,15,8], "; ReducePeriod[2,21,12] = ", ReducePeriod[2,21,12]];
Print["EuclideanGCD[63,105] = ", EuclideanGCD[63,105], "; EuclideanGCDIterative[63,105] = ", EuclideanGCDIterative[63,105]];
Print["FactorsFromPeriod: (7,15,4) -> ", FactorsFromPeriod[7,15,4], "; (2,21,6) -> ", FactorsFromPeriod[2,21,6], "; (2,35,12) -> ", FactorsFromPeriod[2,35,12], "; (14,15,2) -> ", FactorsFromPeriod[14,15,2], "; (2,15,3) -> ", FactorsFromPeriod[2,15,3]];
Print["ClassicalPreprocessing: ", Table[{k, ClassicalPreprocessing[k]}, {k, {2,3,4,6,9,25,27,49,97,121,15,21,1}}]];
Print["edge cases ShorAlgorithm: ", Table[{k, ShorAlgorithm[k,10,20,False]}, {k, {1,0,-15,2,7,97,9,25,27,49,30}}]];
Print["non-integer: ", {ShorAlgorithm[2.5], ShorAlgorithm["15"], ShorFactorComplete[2.5]}];
