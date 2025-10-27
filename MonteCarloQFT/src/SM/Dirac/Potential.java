package SM.Dirac;

import JGJAR.libraries.MyMath.complex.Quaternion;
import JGJAR.libraries.MyMath.linearAlgebra.ComplexMatrix;

public interface Potential 
{
	public abstract ComplexMatrix get(ComplexMatrix psi, int x, int y, int z);

}
