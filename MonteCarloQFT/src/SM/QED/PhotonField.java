package SM.QED;

import JGJAR.libraries.MyMath.complex.Complex;
import JGJAR.libraries.MyMath.linearAlgebra.ComplexMatrix;
import JGJAR.libraries.MyMath.vectors.Vector;
import static SM.Dirac.DiracMatrices.*;
import SM.Dirac.DiracMatrixField;
import SM.Dirac.Potential;
import static SM.Constants.Constants.*;

public class PhotonField 
{
	
	public PhotonField(double[][][][] ph, double[][][][] pht)
	{
		A = ph;
		At = pht;
		//System.out.println(A[1][1][1][0]);
	}
	public double[][][][] A, At;
	
	public static Complex deriv2(double dx, Complex f3, Complex f2, Complex f1)
	{
		return Complex.divide(Complex.subtract(Complex.add(f3, f1), Complex.multiply(f2, Complex.TWO)), new Complex(dx*dx, 0));
		
	}
	
	public void step(double dt, double dl, DiracMatrixField[] fields, double q[], Potential[] pot)
	{
		double[][][][] B = A;
		for(int x = 1; x<A.length-1; x++)
		{
			for(int y = 1; y<A[0].length-1; y++)
			{
				for(int z = 1; z<A[0][0].length-1; z++)
				{
					double dAx0 = (B[x+1][y][z][0]+B[x-1][y][z][0]-2*B[x][y][z][0])/(dl*dl);
					double dAy0 = (B[x][y+1][z][0]+B[x][y-1][z][0]-2*B[x][y][z][0])/(dl*dl);
					double dAz0 = (B[x][y][z+1][0]+B[x][y][z-1][0]-2*B[x][y][z][0])/(dl*dl);
					
					double dAx1 = (B[x+1][y][z][1]+B[x-1][y][z][1]-2*B[x][y][z][1])/(dl*dl);
					double dAy1 = (B[x][y+1][z][1]+B[x][y-1][z][1]-2*B[x][y][z][1])/(dl*dl);
					double dAz1 = (B[x][y][z+1][1]+B[x][y][z-1][1]-2*B[x][y][z][1])/(dl*dl);
					
					double dAx2 = (B[x+1][y][z][2]+B[x-1][y][z][2]-2*B[x][y][z][2])/(dl*dl);
					double dAy2 = (B[x][y+1][z][2]+B[x][y-1][z][2]-2*B[x][y][z][2])/(dl*dl);
					double dAz2 = (B[x][y][z+1][2]+B[x][y][z-1][2]-2*B[x][y][z][2])/(dl*dl);
					
					double dAx3 = (B[x+1][y][z][3]+B[x-1][y][z][3]-2*B[x][y][z][3])/(dl*dl);
					double dAy3 = (B[x][y+1][z][3]+B[x][y-1][z][3]-2*B[x][y][z][3])/(dl*dl);
					double dAz3 = (B[x][y][z+1][3]+B[x][y][z-1][3]-2*B[x][y][z][3])/(dl*dl);
					
					/*double xt0 = (At[x+1][y][z][0]-At[x-1][y][z][0])/dl;
					double yt0 = (At[x][y+1][z][0]-At[x][y-1][z][0])/dl;
					double zt0 = (At[x][y][z+1][0]-At[x][y][z-1][0])/dl;
					
					double xt1 = (At[x+1][y][z][1]-At[x-1][y][z][1])/dl;
					double xy1 = (A[x+1][y+1][z][1]+A[x-1][y-1][z][1]-A[x+1][y-1][z][1]-A[x-1][y+1][z][1])/(dl*dl);
					double xz1 = (A[x+1][y][z+1][1]+A[x-1][y][z-1][1]-A[x+1][y][z-1][1]-A[x-1][y][z+1][1])/(dl*dl);
					
					double yt2 = (At[x][y+1][z][2]-At[x][y-1][z][2])/dl;
					double yx2 = (A[x+1][y+1][z][2]+A[x-1][y-1][z][2]-A[x+1][y-1][z][2]-A[x-1][y+1][z][2])/(dl*dl);
					double yz2 = (A[x][y+1][z+1][2]+A[x][y-1][z-1][2]-A[x][y+1][z-1][2]-A[x][y-1][z+1][2])/(dl*dl);
					
					double zt3 = (At[x][y][z+1][3]-At[x][y][z-1][3])/dl;
					double zx3 = (A[x+1][y][z+1][3]+A[x-1][y][z-1][3]-A[x+1][y][z-1][3]-A[x-1][y][z+1][3])/(dl*dl);
					double zy3 = (A[x][y+1][z+1][3]+A[x][y-1][z-1][3]-A[x][y+1][z-1][3]-A[x][y-1][z+1][3])/(dl*dl);*/
					
					//dAy0 = 0;
					dAz0 = 0;
					//dAy1 = 0;
					dAz1 = 0;
					//dAy2 = 0;
					dAz2 = 0;
					//dAy3 = 0;
					dAz3 = 0;
					
					Complex PsiG0 = Complex.ZERO;
					Complex PsiG1 = Complex.ZERO;
					Complex PsiG2 = Complex.ZERO;
					Complex PsiG3 = Complex.ZERO;
					
					for(int i = 0; i<fields.length; i++)
					{
						Complex coef = new Complex(q[i], 0);
						//Complex coef = new Complex(0, q[i]/fields[i].m);
						
						PsiG0 = Complex.add(PsiG0, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA0), fields[i].getPsi(x, y, z)).get(0, 0)));
						PsiG1 = Complex.add(PsiG1, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA1), fields[i].getPsi(x, y, z)).get(0, 0)));
						PsiG2 = Complex.add(PsiG2, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA2), fields[i].getPsi(x, y, z)).get(0, 0)));
						//PsiG3 = Complex.add(PsiG3, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA3), fields[i].getPsi(x, y, z)).get(0, 0)));
						
						/*ComplexMatrix gt = ComplexMatrix.mult(GAMMA0, fields[i].getDt(x, y, z, dl, new Potential[]{pot[i]}));
						
						Complex[][] dx = fields[i].getDx(x, y, z, dl);
						
						ComplexMatrix gx = ComplexMatrix.mult(GAMMA1, new ComplexMatrix(new Complex[][]{{dx[0][0], dx[1][0], dx[2][0], dx[3][0]}}));
						ComplexMatrix gy = ComplexMatrix.mult(GAMMA2, new ComplexMatrix(new Complex[][]{{dx[0][1], dx[1][1], dx[2][1], dx[3][1]}}));
						
						ComplexMatrix p = ComplexMatrix.add(gt, ComplexMatrix.add(gx, gy));
						
						PsiG0 = Complex.add(PsiG0, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA0), p).get(0, 0)));
						PsiG1 = Complex.add(PsiG1, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA1), p).get(0, 0)));
						PsiG2 = Complex.add(PsiG2, Complex.multiply(coef, ComplexMatrix.mult(ComplexMatrix.mult(fields[i].getPsiBar(x, y, z), GAMMA2), p).get(0, 0)));*/
						
					}
					double dAt0 = /*(*/dAx0+dAy0+dAz0+PsiG0.Re/*+xt1+yt2+zt3)/2*/;
					double dAt1 = /*2*/dAx1+dAy1+dAz1-PsiG1.Re/*+yx2+zx3-xt0*/;
					double dAt2 = dAx2+2*dAy2+dAz2-PsiG2.Re/*+xy1+zy3-yt0*/;
					double dAt3 = dAx3+dAy3+/*2*/dAz3-PsiG3.Re/*+xz1+yz2-zt0*/;
					/*Complex dAt1 = Complex.subtract(PsiG1, Complex.add(Complex.add(dAx1, dAy1), dAz1));
					Complex dAt2 = Complex.subtract(PsiG2, Complex.add(Complex.add(dAx2, dAy2), dAz2));
					Complex dAt3 = Complex.subtract(PsiG3, Complex.add(Complex.add(dAx3, dAy3), dAz3));*/
					//double tmp1 = A[x][y][z][0], tmp2 = A[x][y][z][1], tmp3 = A[x][y][z][2], tmp4 = A[x][y][z][3]; 
					
					A[x][y][z][0] = A[x][y][z][0]+At[x][y][z][0]*dt;
					A[x][y][z][1] = A[x][y][z][1]+At[x][y][z][1]*dt;
					A[x][y][z][2] = A[x][y][z][2]+At[x][y][z][2]*dt;
					//A[x][y][z][3] = A[x][y][z][3]+At[x][y][z][3]*dt;
					
					At[x][y][z][0] = At[x][y][z][0]+c*c*dt*dAt0;
					At[x][y][z][1] = At[x][y][z][1]+c*c*dt*dAt1;
					At[x][y][z][2] = At[x][y][z][2]+c*c*dt*dAt2;
					//At[x][y][z][3] = At[x][y][z][3]+c*c*dt*dAt3;
					
				}
				
			}
			
		}
		
	}
	/*public double getDmn(int m, int n, int x, int y, int z)
	{
		
		
	}*/
	/*public void finalSolve(double dl)
	{
		for(int x = 1; x<A.length-1; x++)
		{
			for(int y = 1; y<A[0].length-1; y++)
			{
				for(int z = 1; z<A[0][0].length-1; z++)
				{
					A[x][y][z][0]= dl*A[x][y][z][0]+A[x-1][y][z][0];
					
				}
				
			}
			
		}
		
	}*/
	private static double lap(int x, int y, int z, int mu, double[][][][] A, double dl)
	{
		double dx = 0, dy = 0, dz = 0;
		dx = (A[x+1][y][z][mu]+A[x-1][y][z][mu]-2*A[x][y][z][mu])/(dl*dl);
		dy = (A[x][y+1][z][mu]+A[x][y-1][z][mu]-2*A[x][y][z][mu])/(dl*dl);
		dz = (A[x][y][z+1][mu]+A[x][y][z-1][mu]-2*A[x][y][z][mu])/(dl*dl);
		/*dy = 0;
		dz = 0;*/
		//dx = A[x-1][y][z][mu]/2+A[x+1][y][z][mu]/2-A[x][y][z][mu];
		/*if(dx.Re*dx.Re<=0.0003)
		{
			/*dx1 = Complex.divide(Complex.subtract(Complex.add(A[x][y][z][mu], A[x-2][y][z][mu]), Complex.multiply(Complex.TWO, A[x][y][z][mu])), new Complex(dl*dl, 0));
			if()*//*
			dx = Complex.ZERO;
			
		}*/
		return dx;
	}
	public double AbsSqr(Complex z)
	{
		return z.Re*z.Re+z.Im*z.Im;
		
	}
	public double getProb(int x, int y, int z, double dl)
	{
		Vector E = getE(x, y, z, dl);
		Vector B = getB(x, y, z, dl);
		return E.x*E.x+B.x*B.x*c*c+E.y*E.y+B.z*B.z*c*c+E.z*E.z+B.y*B.y*c*c;
		
	}
	public Vector getE(int x, int y, int z, double dl)
	{
		double fx = (A[x+1][y][z][0]-A[x][y][z][0])/dl;
		double fy = (A[x][y+1][z][0]-A[x][y][z][0])/dl;
		double fz = (A[x][y][z+1][0]-A[x][y][z][0])/dl;
		
		return new Vector(-fx-At[x][y][z][1], -fy-At[x][y][z][2], -fz-At[x][y][z][3]);
		
	}
	public Vector getB(int x, int y, int z, double dl)
	{
		double zy = -(A[x][y+1][z][3]-A[x][y][z][3])/dl;
		double yz = -(A[x][y][z+1][2]-A[x][y][z][2])/dl;
		
		double xz = -(A[x][y][z+1][1]-A[x][y][z][1])/dl;
		double zx = -(A[x+1][y][z][3]-A[x][y][z][3])/dl;
		
		double yx = -(A[x+1][y][z][2]-A[x][y][z][2])/dl;
		double xy = -(A[x][y+1][z][1]-A[x][y][z][1])/dl;
		
		return new Vector(zy-yz, xz-zx, yx-xy);
		
		
	}
	public double getN(int x)
	{
		double E = getE(x, 1, 1, 1).x;
		double nu = E/A[x][1][1][0];
		return A[x][1][1][0]/(DIRAC*nu);
		
	}

}
