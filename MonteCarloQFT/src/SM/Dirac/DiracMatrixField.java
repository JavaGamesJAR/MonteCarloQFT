package SM.Dirac;

import static SM.Constants.Constants.*;
import static SM.Dirac.DiracMatrices.*;
import JGJAR.libraries.MyMath.complex.Complex;
import JGJAR.libraries.MyMath.linearAlgebra.ComplexMatrix;
import JGJAR.libraries.MyMath.vectors.Vector;

public class DiracMatrixField 
{
	public DiracMatrixField(Complex[][][] psi1, Complex[][][] psi2, Complex[][][] psi3, Complex[][][] psi4, double m)
	{
		this.psi1 = psi1;
		this.psi2 = psi2;
		this.psi3 = psi3;
		this.psi4 = psi4;
		this.m = m;
		
	}
	public Complex[][][] psi1, psi2, psi3, psi4;
	public double m;
	
	public void step(double dt, double dl, Potential pot[])
	{
		Complex[][][] phi1 = psi1;
		Complex[][][] phi2 = psi2;
		Complex[][][] phi3 = psi3;
		Complex[][][] phi4 = psi4;
		for(int x = 1; x<psi1.length-1; x++)
		{
			for(int y = 1; y<psi1[0].length-1; y++)
			{
				for(int z = 1; z<psi1[0][0].length-1; z++)
				{
					/*Complex dx1 = Complex.divide(Complex.subtract(psi1[x+1][y][z], psi1[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy1 = Complex.divide(Complex.subtract(psi1[x][y+1][z], psi1[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz1 = Complex.divide(Complex.subtract(psi1[x][y][z+1], psi1[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx2 = Complex.divide(Complex.subtract(psi2[x+1][y][z], psi2[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy2 = Complex.divide(Complex.subtract(psi2[x][y+1][z], psi2[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz2 = Complex.divide(Complex.subtract(psi2[x][y][z+1], psi2[x][y][z-1]), new Complex(2*dl, 0));

					Complex dx3 = Complex.divide(Complex.subtract(psi3[x+1][y][z], psi3[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy3 = Complex.divide(Complex.subtract(psi3[x][y+1][z], psi3[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz3 = Complex.divide(Complex.subtract(psi3[x][y][z+1], psi3[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx4 = Complex.divide(Complex.subtract(psi4[x+1][y][z], psi4[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy4 = Complex.divide(Complex.subtract(psi4[x][y+1][z], psi4[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz4 = Complex.divide(Complex.subtract(psi4[x][y][z+1], psi4[x][y][z-1]), new Complex(2*dl, 0));*/
					
					Complex dx1 = Complex.divide(Complex.subtract(phi1[x+1][y][z], phi1[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy1 = Complex.divide(Complex.subtract(phi1[x][y+1][z], phi1[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz1 = Complex.divide(Complex.subtract(phi1[x][y][z+1], phi1[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx2 = Complex.divide(Complex.subtract(phi2[x+1][y][z], phi2[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy2 = Complex.divide(Complex.subtract(phi2[x][y+1][z], phi2[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz2 = Complex.divide(Complex.subtract(phi2[x][y][z+1], phi2[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx3 = Complex.divide(Complex.subtract(phi3[x+1][y][z], phi3[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy3 = Complex.divide(Complex.subtract(phi3[x][y+1][z], phi3[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz3 = Complex.divide(Complex.subtract(phi3[x][y][z+1], phi3[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx4 = Complex.divide(Complex.subtract(phi4[x+1][y][z], phi4[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy4 = Complex.divide(Complex.subtract(phi4[x][y+1][z], phi4[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz4 = Complex.divide(Complex.subtract(phi4[x][y][z+1], phi4[x][y][z-1]), new Complex(2*dl, 0));
					
					/*Complex dx1 = Complex.divide(Complex.subtract(phi1[x+1][y][z], phi1[x][y][z]), new Complex(dl, 0));
					Complex dy1 = Complex.divide(Complex.subtract(phi1[x][y+1][z], phi1[x][y][z]), new Complex(dl, 0));
					Complex dz1 = Complex.divide(Complex.subtract(phi1[x][y][z+1], phi1[x][y][z]), new Complex(dl, 0));
					
					Complex dx2 = Complex.divide(Complex.subtract(phi2[x+1][y][z], phi2[x][y][z]), new Complex(dl, 0));
					Complex dy2 = Complex.divide(Complex.subtract(phi2[x][y+1][z], phi2[x][y][z]), new Complex(dl, 0));
					Complex dz2 = Complex.divide(Complex.subtract(phi2[x][y][z+1], phi2[x][y][z]), new Complex(dl, 0));
					
					Complex dx3 = Complex.divide(Complex.subtract(phi3[x+1][y][z], phi3[x][y][z]), new Complex(dl, 0));
					Complex dy3 = Complex.divide(Complex.subtract(phi3[x][y+1][z], phi3[x][y][z]), new Complex(dl, 0));
					Complex dz3 = Complex.divide(Complex.subtract(phi3[x][y][z+1], phi3[x][y][z]), new Complex(dl, 0));
					
					Complex dx4 = Complex.divide(Complex.subtract(phi4[x+1][y][z], phi4[x][y][z]), new Complex(dl, 0));
					Complex dy4 = Complex.divide(Complex.subtract(phi4[x][y+1][z], phi4[x][y][z]), new Complex(dl, 0));
					Complex dz4 = Complex.divide(Complex.subtract(phi4[x][y][z+1], phi4[x][y][z]), new Complex(dl, 0));*/
					
					ComplexMatrix U = pot[0].get(getPsi(x, y, z), x, y, z);
					
					for(int i = 1; i<pot.length; i++)
					{
						U = ComplexMatrix.add(U, pot[i].get(getPsi(x, y, z), x, y, z));
						
					}
					
					/*Complex dt1 = Complex.subtract(Complex.add(Complex.multiply(psi1[x][y][z], new Complex(0, -m*c/DIRAC)), Complex.divide(U.get(0, 0), new Complex(0, DIRAC*c))), Complex.add(dx4, Complex.add(dy4, dz3)));
					Complex dt2 = Complex.subtract(Complex.add(Complex.add(Complex.multiply(psi2[x][y][z], new Complex(0, -m*c/DIRAC)), Complex.divide(U.get(0, 1), new Complex(0, DIRAC*c))), Complex.add(dy3, dz4)), dx3);
					Complex dt3 = Complex.subtract(Complex.add(Complex.multiply(psi3[x][y][z], new Complex(0, m*c/DIRAC)), Complex.divide(U.get(0, 2), new Complex(0, DIRAC*c))), Complex.add(dx2, Complex.add(dy2, dz1)));
					Complex dt4 = Complex.subtract(Complex.add(Complex.add(Complex.multiply(psi4[x][y][z], new Complex(0, m*c/DIRAC)), Complex.divide(U.get(0, 3), new Complex(0, DIRAC*c))), Complex.add(dy1, dz2)), dx1);*/
					
					//Complex dt1 = Complex.add(Complex.subtract(Complex.multiply(Complex.add(psi1[x][y][z], Complex.divide(U.get(0, 0), new Complex(c2/m, 0))), new Complex(0, m*c/DIRAC)), Complex.add(dx4, dz3)), Complex.multiply(dy4, Complex.I));
					//Complex dt2 = Complex.add(Complex.subtract(Complex.multiply(Complex.add(psi2[x][y][z], Complex.divide(U.get(0, 1), new Complex(c2/m, 0))), new Complex(0, m*c/DIRAC)), Complex.add(dx3, Complex.multiply(dy3, Complex.I))), dz4);
					//Complex dt3 = Complex.add(Complex.subtract(Complex.multiply(Complex.add(psi3[x][y][z], Complex.divide(U.get(0, 2), new Complex(c2/m, 0))), new Complex(0, -m*c/DIRAC)), Complex.add(dx2, dz1)), Complex.multiply(dy2, Complex.I));
					//Complex dt4 = Complex.add(Complex.subtract(Complex.multiply(Complex.add(psi4[x][y][z], Complex.divide(U.get(0, 3), new Complex(c2/m, 0))), new Complex(0, -m*c/DIRAC)), Complex.add(dx1, Complex.multiply(dy1, Complex.I))), dz2);
					
					Complex dt1 = Complex.subtract(Complex.multiply(dy4, Complex.I), Complex.add(dx4, dz3));
					dt1 = Complex.add(dt1, Complex.multiply(psi1[x][y][z], new Complex(0, -m*c/DIRAC)));
					dt1 = Complex.add(dt1, Complex.multiply(U.get(0, 0), new Complex(0, -1/DIRAC/c)));
					Complex dt2 = Complex.subtract(dz4, Complex.add(dx3, Complex.multiply(dy3, Complex.I)));
					dt2 = Complex.add(dt2, Complex.multiply(psi2[x][y][z], new Complex(0, -m*c/DIRAC)));
					dt2 = Complex.add(dt2, Complex.multiply(U.get(0, 1), new Complex(0, -1/DIRAC/c)));
					Complex dt3 = Complex.subtract(Complex.multiply(dy2, Complex.I), Complex.add(dz1, dx2));
					dt3 = Complex.add(dt3, Complex.multiply(psi3[x][y][z], new Complex(0, m*c/DIRAC)));
					dt3 = Complex.add(dt3, Complex.multiply(U.get(0, 2), new Complex(0, 1/DIRAC/c)));
					Complex dt4 = Complex.subtract(dz2, Complex.add(dx1, Complex.multiply(dy1, Complex.I)));
					dt4 = Complex.add(dt4, Complex.multiply(psi4[x][y][z], new Complex(0, m*c/DIRAC)));
					dt4 = Complex.add(dt4, Complex.multiply(U.get(0, 3), new Complex(0, 1/DIRAC/c)));
					
					/*dt1 = Complex.add(dt1, Complex.divide(U.get(0, 0), new Complex(0, DIRAC*c)));
					dt2 = Complex.add(dt2, Complex.divide(U.get(0, 1), new Complex(0, DIRAC*c)));
					dt3 = Complex.add(dt3, Complex.divide(U.get(0, 2), new Complex(0, -DIRAC*c)));
					dt4 = Complex.add(dt4, Complex.divide(U.get(0, 3), new Complex(0, -DIRAC*c)));*/
					/*if(x==1&&y==1&&z==1)
					{
						System.out.println(psi1[1][1][1]+" "+Complex.multiply(dt1, new Complex(c*dt)));
						
					}*/
					
					psi1[x][y][z] = Complex.add(psi1[x][y][z], Complex.multiply(dt1, new Complex(-dt)));
					psi2[x][y][z] = Complex.add(psi2[x][y][z], Complex.multiply(dt2, new Complex(-dt)));
					psi3[x][y][z] = Complex.add(psi3[x][y][z], Complex.multiply(dt3, new Complex(-dt)));
					psi4[x][y][z] = Complex.add(psi4[x][y][z], Complex.multiply(dt4, new Complex(-dt)));
					
				}
				
			}
			
		}
		
	}
	public void step(double dt, double dl)
	{
		for(int x = 1; x<psi1.length-1; x++)
		{
			for(int y = 1; y<psi1[0].length-1; y++)
			{
				for(int z = 1; z<psi1[0][0].length-1; z++)
				{
					Complex dx1 = Complex.divide(Complex.subtract(psi1[x+1][y][z], psi1[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy1 = Complex.divide(Complex.subtract(psi1[x][y+1][z], psi1[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz1 = Complex.divide(Complex.subtract(psi1[x][y][z+1], psi1[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx2 = Complex.divide(Complex.subtract(psi2[x+1][y][z], psi2[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy2 = Complex.divide(Complex.subtract(psi2[x][y+1][z], psi2[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz2 = Complex.divide(Complex.subtract(psi2[x][y][z+1], psi2[x][y][z-1]), new Complex(2*dl, 0));

					Complex dx3 = Complex.divide(Complex.subtract(psi3[x+1][y][z], psi3[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy3 = Complex.divide(Complex.subtract(psi3[x][y+1][z], psi3[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz3 = Complex.divide(Complex.subtract(psi3[x][y][z+1], psi3[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dx4 = Complex.divide(Complex.subtract(psi4[x+1][y][z], psi4[x-1][y][z]), new Complex(2*dl, 0));
					Complex dy4 = Complex.divide(Complex.subtract(psi4[x][y+1][z], psi4[x][y-1][z]), new Complex(2*dl, 0));
					Complex dz4 = Complex.divide(Complex.subtract(psi4[x][y][z+1], psi4[x][y][z-1]), new Complex(2*dl, 0));
					
					Complex dt1 = Complex.add(Complex.subtract(Complex.multiply(psi1[x][y][z], new Complex(0, -m*c/DIRAC)), Complex.add(dx4, dz3)), Complex.multiply(dy4, Complex.I));
					Complex dt2 = Complex.add(Complex.subtract(Complex.multiply(psi2[x][y][z], new Complex(0, -m*c/DIRAC)), Complex.add(dx3, Complex.multiply(dy3, Complex.I))), dz4);
					Complex dt3 = Complex.add(Complex.subtract(Complex.multiply(psi3[x][y][z], new Complex(0, m*c/DIRAC)), Complex.add(dx2, dz1)), Complex.multiply(dy2, Complex.I));
					Complex dt4 = Complex.add(Complex.subtract(Complex.multiply(psi4[x][y][z], new Complex(0, m*c/DIRAC)), Complex.add(dx1, Complex.multiply(dy1, Complex.I))), dz2);
					
					psi1[x][y][z] = Complex.add(psi1[x][y][z], Complex.multiply(dt1, new Complex(c*dt)));
					psi2[x][y][z] = Complex.add(psi2[x][y][z], Complex.multiply(dt2, new Complex(c*dt)));
					psi3[x][y][z] = Complex.add(psi3[x][y][z], Complex.multiply(dt3, new Complex(c*dt)));
					psi4[x][y][z] = Complex.add(psi4[x][y][z], Complex.multiply(dt4, new Complex(c*dt)));
					
				}
				
			}
			
		}
		
	}
	private double absSqr(Complex z)
	{
		return z.Re*z.Re+z.Im*z.Im;
		
	}
	public double getProb(int x, int y, int z)
	{
		return absSqr(psi1[x][y][z])+absSqr(psi2[x][y][z])+absSqr(psi3[x][y][z])+absSqr(psi4[x][y][z]);
		
	}
	public double getProbAbs(int x, int y, int z)
	{
		return getProb(x, y, z)-ComplexMatrix.mult(getPsiBarC(x, y, z), getPsiC(x, y, z)).get(0, 0).Re;
		
	}
	public double getProbForPot(int x, int y, int z)
	{
		return ComplexMatrix.mult(ComplexMatrix.mult(getPsiBar(x, y, z), GAMMA0), getPsi(x, y, z)).get(0, 0).Re
				-ComplexMatrix.mult(ComplexMatrix.mult(getPsiBarC(x, y, z), GAMMA0), getPsiC(x, y, z)).get(0, 0).Re;
		
	}
	public double getProb1(int x, int y, int z)
	{
		return absSqr(psi1[x][y][z]);
		
	}
	public double getProb2(int x, int y, int z)
	{
		return absSqr(psi2[x][y][z]);
		
	}
	public double getProb3(int x, int y, int z)
	{
		return absSqr(psi3[x][y][z]);
		
	}
	public double getProb4(int x, int y, int z)
	{
		return absSqr(psi4[x][y][z]);
		
	}
	public ComplexMatrix getPsi(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{psi1[x][y][z],
												 psi2[x][y][z],
												 psi3[x][y][z],
												 psi4[x][y][z]}});
		
	}
	public ComplexMatrix getPsiStar(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{psi1[x][y][z].conjugate(),
												 psi2[x][y][z].conjugate(),
												 psi3[x][y][z].conjugate(),
												 psi4[x][y][z].conjugate()}});
		
	}
	public ComplexMatrix getPsiT(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{psi1[x][y][z].conjugate()}, {psi2[x][y][z].conjugate()}, {psi3[x][y][z].conjugate()}, {psi4[x][y][z].conjugate()}});
		
	}
	public ComplexMatrix getPsiC(int x, int y, int z)
	{
		return ComplexMatrix.mult(ChargeConj, getPsiBar(x, y, z));
		
	}
	public ComplexMatrix getPsiCT(int x, int y, int z)
	{
		return ComplexMatrix.mult(ChargeConj, getPsiT(x, y, z));
		
	}
	public ComplexMatrix getPsiBarC(int x, int y, int z)
	{
		return ComplexMatrix.mult(Cbar, getPsi(x, y, z));
		//return new ComplexMatrix(new Complex[][]{{psi4[x][y][z]}, {Complex.multiply(psi3[x][y][z], NEGONE)}, {Complex.multiply(psi2[x][y][z], NEGONE)}, {psi1[x][y][z]}});
		//return new ComplexMatrix(new Complex[][]{{Complex.multiply(psi4[x][y][z], NEGI), Complex.multiply(psi3[x][y][z], I), Complex.multiply(psi2[x][y][z], I), Complex.multiply(psi1[x][y][z], NEGI)}});
		//ComplexMatrix psic = ComplexMatrix.mult(new ComplexMatrix(new Complex[][]{{psi1[x][y][z].conjugate()}, {psi2[x][y][z].conjugate()}, {Complex.multiply(psi3[x][y][z].conjugate(), new Complex(-1, 0))}, {Complex.multiply(psi4[x][y][z].conjugate(), new Complex(-1, 0))}}), ChargeConj);;
		/*ComplexMatrix psic = getPsiC(x, y, z);
		return new ComplexMatrix(new Complex[][]{{psic.get(0, 0).conjugate(), psic.get(1, 0).conjugate(), Complex.multiply(psic.get(2, 0).conjugate(), new Complex(-1, 0)), Complex.multiply(psic.get(3, 0).conjugate(), new Complex(-1, 0))}});*/
		
	}
	public Vector getPositionMean()
	{
		Vector xrho = new Vector(0,0,0);
		double rho = 0;
		
		for(int x = 1; x<psi1.length-1; x++)
		{
			for(int y = 1; y<psi1[0].length-1; y++)
			{
				for(int z = 1; z<psi1[0][0].length-1; z++)
				{
					xrho = Vector.add(xrho, Vector.multiply(new Vector(x,y,z), getProb(x, y, z)));
					rho += getProb(x,y,z);
				}
				
			}
			
		}
		return Vector.multiply(xrho, 1/rho);
	}
	public ComplexMatrix getPsiBar(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{psi1[x][y][z].conjugate()}, {psi2[x][y][z].conjugate()}, {Complex.multiply(psi3[x][y][z].conjugate(), new Complex(-1, 0))}, {Complex.multiply(psi4[x][y][z].conjugate(), new Complex(-1, 0))}});
		
	}
	public ComplexMatrix getLeftChiral(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{Complex.divide(Complex.subtract(psi1[x][y][z], psi3[x][y][z]), Complex.TWO),
												  Complex.divide(Complex.subtract(psi2[x][y][z], psi4[x][y][z]), Complex.TWO),
												  Complex.divide(Complex.subtract(psi3[x][y][z], psi1[x][y][z]), Complex.TWO),
												  Complex.divide(Complex.subtract(psi4[x][y][z], psi2[x][y][z]), Complex.TWO)}});
		
	}
	public ComplexMatrix getRightChiral(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{Complex.divide(Complex.add(psi1[x][y][z], psi3[x][y][z]), Complex.TWO),
												  Complex.divide(Complex.add(psi2[x][y][z], psi4[x][y][z]), Complex.TWO),
												  Complex.divide(Complex.add(psi3[x][y][z], psi1[x][y][z]), Complex.TWO),
												  Complex.divide(Complex.add(psi4[x][y][z], psi2[x][y][z]), Complex.TWO)}});
		
	}
	public ComplexMatrix getRightBar(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{Complex.divide(Complex.add(psi1[x][y][z], psi3[x][y][z]), Complex.TWO)},
												 {Complex.divide(Complex.add(psi2[x][y][z], psi4[x][y][z]), Complex.TWO)},
												 {Complex.divide(Complex.add(psi1[x][y][z], psi3[x][y][z]), Complex.TWO)},
												 {Complex.divide(Complex.add(psi2[x][y][z], psi4[x][y][z]), Complex.TWO)}});
		
	}
	public double getRightProb(int x, int y, int z)
	{
		return (absSqr(Complex.add(psi1[x][y][z], psi3[x][y][z]))+absSqr(Complex.add(psi2[x][y][z], psi4[x][y][z])))/2;
		
	}
	public double getLeftProb(int x, int y, int z)
	{
		ComplexMatrix r = getLeftChiral(x, y, z);
		return absSqr(r.get(0, 0))+absSqr(r.get(0, 1))-absSqr(r.get(0, 2))-absSqr(r.get(0, 3));
		
	}
	public double getS(int x, int y, int z)
	{
		return absSqr(psi1[x][y][z])+absSqr(psi2[x][y][z])-absSqr(psi3[x][y][z])-absSqr(psi4[x][y][z]);
		
	}
	public double getP(int x, int y, int z)
	{
		return Complex.multiply(psi3[x][y][z], psi1[x][y][z].conjugate()).Re+Complex.multiply(psi4[x][y][z], psi2[x][y][z].conjugate()).Re
				-Complex.multiply(psi1[x][y][z], psi3[x][y][z].conjugate()).Re-Complex.multiply(psi2[x][y][z], psi4[x][y][z].conjugate()).Re;
		
	}
	public double[] getV(int x, int y, int z)
	{
		double T = absSqr(psi1[x][y][z])+absSqr(psi2[x][y][z])+absSqr(psi3[x][y][z])+absSqr(psi4[x][y][z]);
		double X = Complex.multiply(psi1[x][y][z], psi4[x][y][z].conjugate()).Re+Complex.multiply(psi2[x][y][z], psi3[x][y][z].conjugate()).Re
				+Complex.multiply(psi3[x][y][z], psi2[x][y][z].conjugate()).Re+Complex.multiply(psi4[x][y][z], psi1[x][y][z].conjugate()).Re;
		double Y = -Complex.multiply(psi1[x][y][z], psi4[x][y][z].conjugate()).Im+Complex.multiply(psi2[x][y][z], psi3[x][y][z].conjugate()).Im
				-Complex.multiply(psi3[x][y][z], psi2[x][y][z].conjugate()).Im+Complex.multiply(psi4[x][y][z], psi1[x][y][z].conjugate()).Im;
		double Z = -Complex.multiply(psi1[x][y][z], psi3[x][y][z].conjugate()).Re+Complex.multiply(psi2[x][y][z], psi4[x][y][z].conjugate()).Re
				+Complex.multiply(psi3[x][y][z], psi1[x][y][z].conjugate()).Re-Complex.multiply(psi4[x][y][z], psi2[x][y][z].conjugate()).Re;
		return new double[]{T, X, Y, Z};
		
	}
	public double[] getA(int x, int y, int z)
	{
		double T = Complex.multiply(psi3[x][y][z], psi1[x][y][z].conjugate()).Re+Complex.multiply(psi4[x][y][z], psi2[x][y][z].conjugate()).Re
				+Complex.multiply(psi1[x][y][z], psi3[x][y][z].conjugate()).Re+Complex.multiply(psi2[x][y][z], psi4[x][y][z].conjugate()).Re;
		double X = Complex.multiply(psi1[x][y][z], psi2[x][y][z].conjugate()).Re+Complex.multiply(psi2[x][y][z], psi1[x][y][z].conjugate()).Re
				+Complex.multiply(psi3[x][y][z], psi4[x][y][z].conjugate()).Re+Complex.multiply(psi4[x][y][z], psi3[x][y][z].conjugate()).Re;
		double Y = -Complex.multiply(psi1[x][y][z], psi2[x][y][z].conjugate()).Im+Complex.multiply(psi2[x][y][z], psi1[x][y][z].conjugate()).Im
				-Complex.multiply(psi3[x][y][z], psi4[x][y][z].conjugate()).Im+Complex.multiply(psi4[x][y][z], psi3[x][y][z].conjugate()).Im;
		double Z = absSqr(psi1[x][y][z])-absSqr(psi2[x][y][z])-absSqr(psi3[x][y][z])+absSqr(psi4[x][y][z]);
		return new double[]{T, X, Y, Z};
		
	}
	public Complex[][] getDx(int x, int y, int z, double dl)
	{
		Complex dx1 = Complex.divide(Complex.subtract(psi1[x+1][y][z], psi1[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy1 = Complex.divide(Complex.subtract(psi1[x][y+1][z], psi1[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz1 = Complex.divide(Complex.subtract(psi1[x][y][z+1], psi1[x][y][z-1]), new Complex(2*dl, 0));
		
		Complex dx2 = Complex.divide(Complex.subtract(psi2[x+1][y][z], psi2[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy2 = Complex.divide(Complex.subtract(psi2[x][y+1][z], psi2[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz2 = Complex.divide(Complex.subtract(psi2[x][y][z+1], psi2[x][y][z-1]), new Complex(2*dl, 0));

		Complex dx3 = Complex.divide(Complex.subtract(psi3[x+1][y][z], psi3[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy3 = Complex.divide(Complex.subtract(psi3[x][y+1][z], psi3[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz3 = Complex.divide(Complex.subtract(psi3[x][y][z+1], psi3[x][y][z-1]), new Complex(2*dl, 0));
		
		Complex dx4 = Complex.divide(Complex.subtract(psi4[x+1][y][z], psi4[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy4 = Complex.divide(Complex.subtract(psi4[x][y+1][z], psi4[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz4 = Complex.divide(Complex.subtract(psi4[x][y][z+1], psi4[x][y][z-1]), new Complex(2*dl, 0));
		
		return new Complex[][]{{dx1, dy1, dz1},{dx2, dy2, dz2},{dx3, dy3, dz3},{dx4, dy4, dz4}};
		
	}
	public ComplexMatrix getDt(int x, int y, int z, double dl, Potential pot[])
	{
		Complex dx1 = Complex.divide(Complex.subtract(psi1[x+1][y][z], psi1[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy1 = Complex.divide(Complex.subtract(psi1[x][y+1][z], psi1[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz1 = Complex.divide(Complex.subtract(psi1[x][y][z+1], psi1[x][y][z-1]), new Complex(2*dl, 0));
		
		Complex dx2 = Complex.divide(Complex.subtract(psi2[x+1][y][z], psi2[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy2 = Complex.divide(Complex.subtract(psi2[x][y+1][z], psi2[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz2 = Complex.divide(Complex.subtract(psi2[x][y][z+1], psi2[x][y][z-1]), new Complex(2*dl, 0));

		Complex dx3 = Complex.divide(Complex.subtract(psi3[x+1][y][z], psi3[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy3 = Complex.divide(Complex.subtract(psi3[x][y+1][z], psi3[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz3 = Complex.divide(Complex.subtract(psi3[x][y][z+1], psi3[x][y][z-1]), new Complex(2*dl, 0));
		
		Complex dx4 = Complex.divide(Complex.subtract(psi4[x+1][y][z], psi4[x-1][y][z]), new Complex(2*dl, 0));
		Complex dy4 = Complex.divide(Complex.subtract(psi4[x][y+1][z], psi4[x][y-1][z]), new Complex(2*dl, 0));
		Complex dz4 = Complex.divide(Complex.subtract(psi4[x][y][z+1], psi4[x][y][z-1]), new Complex(2*dl, 0));
		
		ComplexMatrix U = pot[0].get(getPsi(x, y, z), x, y, z);
		
		for(int i = 1; i<pot.length; i++)
		{
			U = ComplexMatrix.add(U, pot[i].get(getPsi(x, y, z), x, y, z));
			
		}
		
		Complex dt1 = Complex.subtract(Complex.multiply(dy4, Complex.I), Complex.add(dx4, dz3));
		dt1 = Complex.add(dt1, Complex.multiply(psi1[x][y][z], new Complex(0, -m*c/DIRAC)));
		dt1 = Complex.add(dt1, Complex.multiply(U.get(0, 0), new Complex(0, -1/DIRAC/c)));
		Complex dt2 = Complex.subtract(dz4, Complex.add(dx3, Complex.multiply(dy3, Complex.I)));
		dt2 = Complex.add(dt2, Complex.multiply(psi2[x][y][z], new Complex(0, -m*c/DIRAC)));
		dt2 = Complex.add(dt2, Complex.multiply(U.get(0, 1), new Complex(0, -1/DIRAC/c)));
		Complex dt3 = Complex.subtract(Complex.multiply(dy2, Complex.I), Complex.add(dz1, dx2));
		dt3 = Complex.add(dt3, Complex.multiply(psi3[x][y][z], new Complex(0, m*c/DIRAC)));
		dt3 = Complex.add(dt3, Complex.multiply(U.get(0, 2), new Complex(0, 1/DIRAC/c)));
		Complex dt4 = Complex.subtract(dz2, Complex.add(dx1, Complex.multiply(dy1, Complex.I)));
		dt4 = Complex.add(dt4, Complex.multiply(psi4[x][y][z], new Complex(0, m*c/DIRAC)));
		dt4 = Complex.add(dt4, Complex.multiply(U.get(0, 3), new Complex(0, 1/DIRAC/c)));
		
		return new ComplexMatrix(new Complex[][]{{dt1, dt2, dt3, dt4}});
		
	}
	public ComplexMatrix getT(int x, int y, int z)
	{
		ComplexMatrix psi = getPsi(x, y, z), psiB = getPsiBar(x, y, z);
		Complex[][] c = new Complex[4][4];
		
		for(int i = 0; i<4; i++)
		{
			for(int j = 0; j<4; j++)
			{
				c[i][j] = ComplexMatrix.mult(ComplexMatrix.mult(psiB, SIGMA[i][j]), psi).get(0, 0);
				
			}
			
		}
		return new ComplexMatrix(c);
		
	}
	
}
