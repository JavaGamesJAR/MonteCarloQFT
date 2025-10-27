package SM.FinalSolver;

import java.awt.event.*;

import javax.swing.*;

import JGJAR.libraries.MyMath.MyMath;
import JGJAR.libraries.MyMath.complex.Complex;
import JGJAR.libraries.MyMath.complex.Quaternion;
import JGJAR.libraries.MyMath.linearAlgebra.ComplexMatrix;
import JGJAR.libraries.MyMath.vectors.Vector;
import static SM.Constants.Constants.*;
import static SM.Dirac.DiracMatrices.*;
import SM.Dirac.DiracMatrixField;
import SM.Dirac.Potential;
import SM.QED.PhotonField;

import java.awt.*;

public class OneDWay extends JPanel implements Runnable
{
	private static final int WIDTH = /*1920/10*/1024, HEIGHT = /*1050*2/3*/768, N = WIDTH;

	
	//lept
    private final DiracMatrixField electron, positron;
    
    private PhotonField photon1, photon2;
    JSlider y;
    
    int n = 7000;
	double[][] prob1 = new double[N][n];
	double[][] prob2 = new double[N][n];
	
    public OneDWay()
    {
        setPreferredSize(new Dimension(WIDTH, HEIGHT));
        setBackground(Color.black);
        int yd = 3, zd = 3;
        Complex[][][] e1 = new Complex[N][yd][zd], e2 = new Complex[N][yd][zd], e3 = new Complex[N][yd][zd], e4 = new Complex[N][yd][zd];
        Complex[][][] p1 = new Complex[N][yd][zd], p2 = new Complex[N][yd][zd], p3 = new Complex[N][yd][zd], p4 = new Complex[N][yd][zd];
        for(int i = 0; i<N; i++)
        {
        	e1[i][0][0] = Complex.multiply(new Complex(0.03568, 0), Complex.multiply(new Complex(Math.exp(-(i-N/2)*(i-N/2)/150.0), 0), new Complex(Math.cos(i/5.0), Math.sin(-i/5.0))));
        	e2[i][0][0] = /*Complex.multiply(new Complex(0.03568/1.414, 0), Complex.multiply(new Complex(Math.exp(-(i-N/2)*(i-N/2)/250.0), 0), new Complex(Math.cos(i/1.0), Math.sin(i/1.0))))*/Complex.ZERO;
        	e3[i][0][0] = Complex.ZERO;
        	e4[i][0][0] = Complex.ZERO;//Complex.multiply(new Complex(0.03568/1.414, 0), Complex.multiply(new Complex(Math.exp(-(i-N/2)*(i-N/2)/150.0), 0), new Complex(Math.cos(i/5.0), Math.sin(-i/5.0))));
        	
        	p1[i][0][0] = /*Complex.multiply(new Complex(0.03568/1.414, 0), Complex.multiply(new Complex(Math.exp(-(i-N/2-25)*(i-N/2-25)/250.0), 0), new Complex(Math.cos(i/1.0), Math.sin(i/1.0))))*/Complex.ZERO;
        	p2[i][0][0] = Complex.multiply(new Complex(0.03568, 0), Complex.multiply(new Complex(Math.exp(-(i-N/2-20)*(i-N/2-20)/150.0), 0), new Complex(Math.cos(i/5.0), Math.sin(i/5.0))));
        	p3[i][0][0] = Complex.ZERO;//Complex.multiply(new Complex(0.03568/1.414, 0), Complex.multiply(new Complex(Math.exp(-(i-N/2-20)*(i-N/2-20)/150.0), 0), new Complex(Math.cos(i/5.0), Math.sin(i/5.0))));;
        	p4[i][0][0] = Complex.ZERO;
        	
        	for(int j = 0; j<yd; j++)
        	{
        		for(int k = 0; k<zd; k++)
        		{
        			e1[i][j][k] = e1[i][0][0];
        			e2[i][j][k] = e2[i][0][0];
        			e3[i][j][k] = e3[i][0][0];
        			e4[i][j][k] = e4[i][0][0];
        			
        			p1[i][j][k] = p1[i][0][0];
        			p2[i][j][k] = p2[i][0][0];
        			p3[i][j][k] = p3[i][0][0];
        			p4[i][j][k] = p4[i][0][0];
        			
        		}
        		
        	}
        	
        }
        electron = new DiracMatrixField(e1, e2, e3, e4, me);
        positron = new DiracMatrixField(p1, p2, p3, p4, me);
        
        double[][][][] Ae1 = new double[N][yd][zd][4];
        double[][][][] Aet1 = new double[N][yd][zd][4];
        double[][][][] Ae2 = new double[N][yd][zd][4];
        double[][][][] Aet2 = new double[N][yd][zd][4];
        for(int x = 0; x<N; x++)
        {
        	for(int y = 0; y<yd; y++)
            {
        		for(int z = 0; z<zd; z++)
                {
                	for(int mu = 0; mu<4; mu++)
                	{
                		Ae2[x][y][z][mu] = 0;
                		Aet2[x][y][z][mu] = 0;
                		Ae1[x][y][z][mu] = 0;
                		Aet1[x][y][z][mu] = 0;
                		
                	}
                	Ae1[x][y][z][0] = 0.0003568*25*(Math.sqrt(Math.PI)*Math.abs(x-N/2)+50*Math.exp(-(x-N/2)*(x-N/2)/50.0));
                	Ae2[x][y][z][0] = -0.0003568*25*(Math.sqrt(Math.PI)*Math.abs(x-N/2-15)+50*Math.exp(-(x-N/2-15)*(x-N/2-15)/50.0));
                	
                	/*A[x][y][z][0] = Complex.multiply(new Complex(-0.8662*14.14*(x-N/2.0)*erf((x-N/2.0)/14)+0.8662*14.14*(x-N/2.0-25)*erf((x-N/2.0-25)/14)+100*(Math.exp(-(x-N/2.0-25)*(x-N/2.0-25)/200.0)-Math.exp(-(x-N/2)*(x-N/2)/200.0)), 0), new Complex(e, 0));*/
                	//A[x][y][z][0] = Math.exp(-(x-N/2)*(x-N/2)/10000.0)/*Math.sin(x*0.00163624617*2)*/;
                	
                }
            	
            }
        	
        }
        
        photon1 = new PhotonField(Ae1, Aet1);
        photon2 = new PhotonField(Ae2, Aet2);
        
    }
    
    public static void main(String[] args) {
        JFrame frame = new JFrame("It's all wiggily!!!");
        frame.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
        
        OneDWay panel = new OneDWay();
        frame.add(panel);
        frame.setBackground(Color.BLACK);
        frame.pack();
        //position frame to the center of screen
        java.awt.Dimension screen = Toolkit.getDefaultToolkit().getScreenSize();
        frame.setBounds((int)(screen.getWidth() / 2 - frame.getWidth() / 2), 
                        (int)(screen.getHeight() / 2- frame.getHeight() / 2+50),
                        frame.getWidth(), frame.getHeight());
        frame.setVisible(true);
        
        new Thread(panel).start();
        
        while(true){
            panel.repaint();
            try{
                Thread.sleep(50);
            }catch(InterruptedException e){}
        }
    }

    @Override
    public void run(){
        System.out.println("Starting loop");
        double t = 0;
        double dt = 1E-1;
        
        Potential Ue = new Potential() {
			
			@Override
			public ComplexMatrix get(ComplexMatrix psi, int x, int y, int z) 
			{
				Complex A0 = new Complex(photon2.A[x][y][z][0]/*+photon1.A[x][y][z][0]*/);
				Complex A1 = new Complex(photon2.A[x][y][z][1]/*+photon1.A[x][y][z][1]*/);
				Complex A2 = new Complex(photon2.A[x][y][z][2]/*+photon1.A[x][y][z][2]*/);
				Complex A3 = new Complex(photon2.A[x][y][z][3]/*+photon1.A[x][y][z][3]*/);
				ComplexMatrix A = ComplexMatrix.add(ComplexMatrix.add(ComplexMatrix.add(ComplexMatrix.mult(GAMMA3, A3), ComplexMatrix.mult(GAMMA2, A2)), ComplexMatrix.mult(GAMMA1, A1)), ComplexMatrix.mult(GAMMA0, A0));
				return ComplexMatrix.mult(ComplexMatrix.mult(A, psi), new Complex(-1, 0));
				//return new ComplexMatrix(new Complex[][]{{Complex.ZERO, Complex.ZERO, Complex.ZERO, Complex.ZERO}});
				
			}
		};
		
		Potential Up = new Potential() {
			
			@Override
			public ComplexMatrix get(ComplexMatrix psi, int x, int y, int z) 
			{
				Complex A0 = new Complex(photon1.A[x][y][z][0]/*+photon2.A[x][y][z][0]*/);
				Complex A1 = new Complex(photon1.A[x][y][z][1]/*+photon2.A[x][y][z][1]*/);
				Complex A2 = new Complex(photon1.A[x][y][z][2]/*+photon2.A[x][y][z][2]*/);
				Complex A3 = new Complex(photon1.A[x][y][z][3]/*+photon2.A[x][y][z][3]*/);
				ComplexMatrix A = ComplexMatrix.add(ComplexMatrix.add(ComplexMatrix.add(ComplexMatrix.mult(GAMMA3, A3), ComplexMatrix.mult(GAMMA2, A2)), ComplexMatrix.mult(GAMMA1, A1)), ComplexMatrix.mult(GAMMA0, A0));
				return ComplexMatrix.mult(ComplexMatrix.mult(A, psi), new Complex(+1, 0));
				//return new ComplexMatrix(new Complex[][]{{Complex.ZERO, Complex.ZERO, Complex.ZERO, Complex.ZERO}});
				
			}
		};
        
		
        for(int i = 0; i<n; i++)
        {
			t+=/*dt*/1;
			for(int j = 0; j<N; j++)
			{
				prob1[j][i] = electron.getProb(j, 1, 1);
				prob2[j][i] = positron.getProb(j, 1, 1);
				
			}
			
			electron.step(dt, 1, new Potential[]{Ue});
			positron.step(dt, 1, new Potential[]{Up});
			/*photon1.step(dt, 1, new DiracMatrixField[]{electron}, new double[]{-1});
			photon2.step(dt, 1, new DiracMatrixField[]{positron}, new double[]{+1});*/
				
        }
        
    }
    
    @Override
    public void paintComponent(Graphics g)
    {
    	//System.out.println("PaintComp");
    	super.paintComponent(g);
    	Graphics2D g2 = (Graphics2D) g;
    	g2.setStroke(new BasicStroke(1));
        g2.setColor(Color.BLACK);
        g2.fillRect(0, 0, WIDTH, HEIGHT);
        //System.out.println(particles[0].vy);
        for(int i = 0; i < N; i++)
        {
        	for(int j = 0; j<n/7; j++)
        	{
        		g2.setColor(getColor(500-5*2E5*(prob1[i][j*7]+prob2[i][j*7])/2));
        		//g2.setColor(getColor(500-3*2E5*prob1[i][j*7]));
        		//g2.setColor(getColor(500-3E8*prob1[i][j*7]*prob2[i][j*7]));
        		g2.fillRect(i, j, 1, 1);
        		
        	}
        	/*double ep =  1E5*electron.getProb(i, 1, 1);
        	double ep1 = 1E5*electron.getProb(i-1, 1, 1);
        	g2.setColor(Color.blue);
        	g2.drawLine(i, (int)-ep1 + HEIGHT / 2,     i, (int)-ep + HEIGHT / 2);
        	
        	double ph1 =  1E2*(photon1.A[i][1][1][0]+photon2.A[i][1][1][0]);
        	double ph2 = 1E2*(photon1.A[i-1][1][1][0]+photon2.A[i-1][1][1][0]);
        	g2.setColor(Color.cyan);
        	g2.drawLine(i, (int)-ph2 + HEIGHT / 2,     i, (int)-ph1 + HEIGHT / 2);
        	
        	double p =  1E5*positron.getProb(i, 1, 1);
        	double p1 = 1E5*positron.getProb(i-1, 1, 1);
        	g2.setColor(Color.red);
        	g2.drawLine(i, (int)-p1 + HEIGHT / 2,     i, (int)-p + HEIGHT / 2);
        	
        	Complex pos1 = calculatePositronium(i, 1, 1);
        	Complex pos2 = calculatePositronium(i-1, 1, 1);
        	
        	double ps =  1E8*photon1.AbsSqr(pos1);
        	double ps1 = 1E8*photon1.AbsSqr(pos2);
        	g2.setColor(Color.YELLOW);
        	g2.drawLine(i, (int)-ps1 + HEIGHT / 2,     i, (int)-ps + HEIGHT / 2);*/
        	
        }
            
    }
    /*Complex calculatePositronium(int x, int y, int z)
    {
    	Complex phi1 = Complex.multiply(electron.psi1[x][y][z], positron.psi1[x][y][z]);
    	Complex phi2 = Complex.multiply(electron.psi2[x][y][z], positron.psi2[x][y][z]);
    	Complex phi3 = Complex.multiply(electron.psi3[x][y][z], positron.psi3[x][y][z]);
    	Complex phi4 = Complex.multiply(electron.psi4[x][y][z], positron.psi4[x][y][z]);
    	
    	return Complex.add(phi1, Complex.add(phi2, Complex.add(phi3, phi4)));
    	
    }*/
    public Color getColor(double y)
    {
    	//return new Color((float)(12.75*y+97.5)/255f, (float)(-12.75*y+127.5)/255f, 0);
    	return Color.getHSBColor((float)(0.25+3*y/(4*HEIGHT)), 1, 1);
    	
    }

}

