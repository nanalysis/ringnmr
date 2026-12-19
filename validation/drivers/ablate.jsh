import org.comdnmr.modelfree.models.*;
MFModelIso2sf m = new MFModelIso2sf(false, 10.0, 0.0, false);
double[] w = {0.0, 1.0e8, 1.0e9};
double[] j = m.calc(w, 0.90, 0.030, 0.90, 1.0);
System.out.printf("cloreForm=%s  J = [%.4e, %.4e, %.4e]  J(0)*5/(2*tauM) = %.6f%n",
   System.getProperty("ringnmr.cloreForm"), j[0], j[1], j[2], j[0]*5.0/(2.0*10.0e-9));
/exit
