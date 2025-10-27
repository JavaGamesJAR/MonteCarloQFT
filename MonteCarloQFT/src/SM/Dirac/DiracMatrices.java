package SM.Dirac;

import JGJAR.libraries.MyMath.complex.Complex;
import JGJAR.libraries.MyMath.linearAlgebra.ComplexMatrix;

public class DiracMatrices 
{
	private static final Complex ONE = new Complex(1, 0);
	public static final Complex NEGONE = new Complex(-1, 0);
	public static final Complex ZERO = new Complex(0, 0);
	public static final Complex I = new Complex(0, 1);
	public static final Complex NEGI = new Complex(0, -1);
	
	public static ComplexMatrix comm(ComplexMatrix A, ComplexMatrix B)
	{
		return ComplexMatrix.subtract(ComplexMatrix.mult(A, B), ComplexMatrix.mult(B, A));
		
	}
	
	public static final ComplexMatrix GAMMA0 = new ComplexMatrix(new Complex[][]{{ONE, ZERO, ZERO, ZERO},
																				 {ZERO, ONE, ZERO, ZERO},
																				 {ZERO, ZERO, NEGONE, ZERO},
																				 {ZERO, ZERO, ZERO, NEGONE}});
	
	public static final ComplexMatrix GAMMA2 = new ComplexMatrix(new Complex[][]{{ZERO, ZERO, ZERO, NEGONE},
																				 {ZERO, ZERO, NEGONE, ZERO},
																				 {ZERO, ONE, ZERO, ZERO},
																				 {ONE, ZERO, ZERO, ZERO}});
	
	public static final ComplexMatrix GAMMA1 = new ComplexMatrix(new Complex[][]{{ZERO, ZERO, ZERO, NEGI},
																				 {ZERO, ZERO, I, ZERO},
																				 {ZERO, I, ZERO, ZERO},
																				 {NEGI, ZERO, ZERO, ZERO}});
	
	public static final ComplexMatrix GAMMA3 = new ComplexMatrix(new Complex[][]{{ZERO, ZERO, NEGONE, ZERO},
																				 {ZERO, ZERO, ZERO, ONE},
																				 {ONE, ZERO, ZERO, ZERO},
																				 {ZERO, NEGONE, ZERO, ZERO}});
	
	public static final ComplexMatrix GAMMA5 = new ComplexMatrix(new Complex[][]{	{ZERO, ZERO, ONE, ZERO},
																					{ZERO, ZERO, ZERO, ONE},
																					{ONE, ZERO, ZERO, ZERO},
																					{ZERO, ONE, ZERO, ZERO}});
	public static final ComplexMatrix[] GAMMA = new ComplexMatrix[]{GAMMA0, GAMMA1, GAMMA2, GAMMA3};
	public static final ComplexMatrix[][] SIGMA = new ComplexMatrix[4][4];
	static
	{
		for(int i = 0; i<4; i++)
		{
			for(int j = 0; j<4; j++)
			{
				SIGMA[i][j] = ComplexMatrix.mult(comm(GAMMA[i], GAMMA[j]), new Complex(0, 0.5));
				
			}
			
		}
		
	}
	public static final ComplexMatrix ChargeConj = ComplexMatrix.mult(GAMMA2, GAMMA0);
	public static final ComplexMatrix Cbar = GAMMA2;

}