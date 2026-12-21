import org.comdnmr.modelfree.models.*;
// residue 24 of the truth set: the largest cross-term contribution, w4 = 7.2%
MFModelIso2sf m = new MFModelIso2sf(false, 10.0, 0.0, false);
double[] w = {0.0, 5.3e7, 2.73e9, 7.4e7, 3.82e9, 9.6e7, 4.91e9};
double[] j = m.calc(w, 1.0-0.0956, 0.087, 1.0-0.1205, 3.254);
for (int i=0;i<j.length;i++) System.out.printf("%.6e ", j[i]);
System.out.println();
/exit
