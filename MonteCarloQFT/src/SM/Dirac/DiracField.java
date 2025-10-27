package SM.Dirac;

import JGJAR.libraries.MyMath.linearAlgebra.ComplexMatrix;
import JGJAR.libraries.MyMath.vectors.Vector;
import JGJAR.libraries.MyMath.complex.Complex;
import JGJAR.libraries.MyMath.complex.Quaternion;
import static SM.Constants.Constants.*;

public class DiracField 
{	
	public DiracField(Quaternion[][][] psi0, Quaternion[][][] phi0, double mass)
	{
		psi = psi0;
		phi = phi0;
		m = mass;
		
	}
	public Quaternion[][][] psi, phi;
	public double m;
	
	public void step(double dt, double dl)
	{
		for(int x = 1; x<psi.length-1; x++)
		{
			for(int y = 1; y<psi[0].length-1; y++)
			{
				for(int z = 1; z<psi[0][0].length-1; z++)
				{
					Quaternion dpx = Quaternion.divide(Quaternion.subtract(psi[x+1][y][z], psi[x-1][y][z]), new Quaternion(2*dl, 0, 0, 0));
					Quaternion dpy = Quaternion.divide(Quaternion.subtract(psi[x][y+1][z], psi[x][y-1][z]), new Quaternion(2*dl, 0, 0, 0));
					Quaternion dpz = Quaternion.divide(Quaternion.subtract(psi[x][y][z+1], psi[x][y][z-1]), new Quaternion(2*dl, 0, 0, 0));
					
					Quaternion dfx = Quaternion.divide(Quaternion.subtract(phi[x+1][y][z], phi[x-1][y][z]), new Quaternion(2*dl, 0, 0, 0));
					Quaternion dfy = Quaternion.divide(Quaternion.subtract(phi[x][y+1][z], phi[x][y-1][z]), new Quaternion(2*dl, 0, 0, 0));
					Quaternion dfz = Quaternion.divide(Quaternion.subtract(phi[x][y][z+1], phi[x][y][z-1]), new Quaternion(2*dl, 0, 0, 0));
					
					Quaternion dpt = Quaternion.multiply(new Quaternion(m*c/DIRAC, 0, 0, 0), Quaternion.multiply(phi[x][y][z], Quaternion.J));
					dpt = Quaternion.subtract(dpt, Quaternion.add(Quaternion.multiply(Quaternion.I, dpx), Quaternion.add(Quaternion.multiply(Quaternion.J, dpy), Quaternion.multiply(Quaternion.K, dpz))));
					dpt = Quaternion.divide(dpt, Quaternion.I);
					
					Quaternion dft = Quaternion.multiply(new Quaternion(m*c/DIRAC, 0, 0, 0), Quaternion.multiply(psi[x][y][z], Quaternion.J));
					dft = Quaternion.subtract(dft, Quaternion.add(Quaternion.multiply(Quaternion.I, dfx), Quaternion.add(Quaternion.multiply(Quaternion.J, dfy), Quaternion.multiply(Quaternion.K, dfz))));
					dft = Quaternion.divide(dft, Quaternion.I);
					
					psi[x][y][z] = Quaternion.add(psi[x][y][z], Quaternion.multiply(dpt, new Quaternion(dt*c, 0, 0, 0)));
					phi[x][y][z] = Quaternion.add(phi[x][y][z], Quaternion.multiply(dft, new Quaternion(dt*c, 0, 0, 0)));
					
					
				}
				
			}
			
		}
		
	}
	public ComplexMatrix getPsi(int x, int y, int z)
	{
		return new ComplexMatrix(new Complex[][]{{new Complex(psi[x][y][z].a, psi[x][y][z].b)},
												 {new Complex(phi[x][y][z].a, phi[x][y][z].b)},
												 {new Complex(psi[x][y][z].c, psi[x][y][z].d)},
												 {new Complex(phi[x][y][z].c, phi[x][y][z].d)}});
		
	}
	public ComplexMatrix getPsiT(int x, int y, int z)
	{
		return ComplexMatrix.transport(getPsi(x, y, z));
		
	}
	public ComplexMatrix getPsiBar(int x, int y, int z)
	{
		return ComplexMatrix.mult(getPsiT(x, y, z), DiracMatrices.GAMMA0);
		
	}
	public double getProb(int x, int y, int z)
	{
		double a1 = psi[x][y][z].a;
		double b1 = psi[x][y][z].b;
		double c1 = psi[x][y][z].c;
		double d1 = psi[x][y][z].d;
		
		double a2 = phi[x][y][z].a;
		double b2 = phi[x][y][z].b;
		double c2 = phi[x][y][z].c;
		double d2 = phi[x][y][z].d;
		
		return a1*a1+b1*b1+c1*c1+d1*d1+a2*a2+b2*b2+c2*c2+d2*d2;
		
	}
	public Complex getPsi1(int x, int y, int z)
	{
		return new Complex(psi[x][y][z].a, psi[x][y][z].b);
		
	}
	public Complex getPsi2(int x, int y, int z)
	{
		return new Complex(phi[x][y][z].a, phi[x][y][z].b);
		
	}

}
