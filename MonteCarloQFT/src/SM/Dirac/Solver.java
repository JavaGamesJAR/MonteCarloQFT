package SM.Dirac;

import java.awt.event.*;

import javax.swing.*;

import JGJAR.libraries.MyMath.MyMath;
import JGJAR.libraries.MyMath.complex.Quaternion;

import java.awt.*;

public class Solver extends JPanel implements Runnable, MouseListener, MouseMotionListener
{
	private static final int WIDTH = 1920, HEIGHT = 1050, N = 1920;
    private final DiracField particle;
    private int mouseX, mouseY;
    private boolean mouseActive = false;
    
    public Solver(){
        setPreferredSize(new Dimension(WIDTH, HEIGHT));
        setBackground(Color.black);
        addMouseListener(this);
        addMouseMotionListener(this);
        
        Quaternion[][][] psi = new Quaternion[N][7][7];
        Quaternion[][][] phi = new Quaternion[N][7][7];
        int speed = 1500;
        //particles[960].y = -1000;
        for(int i = 0; i<N; i++)
        {
        	psi[i][0][0] = Quaternion.multiply(new Quaternion(0.00564189, 0, 0, 0), Quaternion.exp(new Quaternion((-i*i-N*N/4+i*N)/10000.0, i/10.0, 0, 0)));
        	phi[i][0][0] = new Quaternion(0, 0, 0, 0);
        	for(int j = 0; j<7; j++)
        	{
        		for(int k = 0; k<7; k++)
        		{
        			psi[i][j][k] = psi[i][0][0];
        			phi[i][j][k] = phi[i][0][0];
        			
        		}
        		
        	}
        	//particles[i].y = 100/(i+1)+1000/(N-i+1);
        	
        }
        /*if(false){
            particles[100].vy = speed;
            particles[600].vy = -speed;
            particles[605].vy = speed;
        }*/
        particle = new DiracField(psi, phi, 0.1);
        
    }
    
    public static void main(String[] args) {
        JFrame frame = new JFrame("It's all wiggily!!!");
        frame.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
        
        Solver panel = new Solver();
        frame.add(panel);
        frame.setBackground(Color.BLACK);
        frame.pack();
        //position frame to the center of screen
        java.awt.Dimension screen = Toolkit.getDefaultToolkit().getScreenSize();
        frame.setBounds((int)(screen.getWidth() / 2 - frame.getWidth() / 2), 
                        (int)(screen.getHeight() / 2 - frame.getHeight() / 2),
                        frame.getWidth(), frame.getHeight());
        frame.setVisible(true);
        
        new Thread(panel).start();
        
        while(true){
            panel.repaint();
        }
    }

    @Override
    public void run(){
        System.out.println("Starting loop");
        while(true){
        	particle.step(.1, 1);
        	//System.out.println(particle.psi[N/2-1][0][0]);
            /*try{
                Thread.sleep(1);
            }catch(InterruptedException e){}*/
        }
        
    }
    
    @Override
    public void paintComponent(Graphics g)
    {
    	//System.out.println("PaintComp");
    	super.paintComponent(g);
    	Graphics2D g2 = (Graphics2D) g;
    	g2.setStroke(new BasicStroke(3));
        g2.setColor(Color.BLACK);
        g2.fillRect(0, 0, WIDTH, HEIGHT);
        //System.out.println(particles[0].vy);
        for(int i = 1; i < N; i++)
        {
        	double abs = /*particle.psi[i][0][0].abs()*//*particle.psi[i][1][1].abs()*/10000000*particle.getProb(i, 5, 5);
        	double abs1 = /*particle.psi[i-1][0][0].abs()*//*particle.psi[i-1][1][1].abs()*/10000000*particle.getProb(i-1, 5, 5);
        	g2.setColor(getColor(-abs));
        	g2.drawLine(i, (int)-abs1 + HEIGHT / 2,
                    i, (int)-abs + HEIGHT / 2);
        	
        	//double rightP = 500*particle.
        	
        }
            
    }

    public Color getColor(double y)
    {
    	//return new Color((float)(12.75*y+97.5)/255f, (float)(-12.75*y+127.5)/255f, 0);
    	return Color.getHSBColor((float)(0.25+3*y/(4*HEIGHT)), 1, 1);
    	
    }

    @Override
    public void mousePressed(MouseEvent e){
        mouseX = e.getX();
        mouseY = e.getY();
        mouseActive = true;
    }
    
    @Override
    public void mouseDragged(MouseEvent e){
        mouseX = e.getX();
        mouseY = e.getY();
    }

    @Override
    public void mouseReleased(MouseEvent e){
        mouseActive = false;
    }
    //Ненужное
    @Override
    public void mouseClicked(MouseEvent e){
    }
    @Override
    public void mouseEntered(MouseEvent e){
    }
    @Override
    public void mouseExited(MouseEvent e){
    }
    @Override
    public void mouseMoved(MouseEvent e){
    }
	

}

