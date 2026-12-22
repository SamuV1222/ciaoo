x_test = 0.25; y_test = 0.25;


grad_exact_4=@(x,y) [2*pi*cos(2*pi*x).*sin(2*pi*y);
                     2*pi*sin(2*pi*x).*cos(2*pi*y)];



grad_test=grad_exact_4(x_test,y_test)



T_max=5;

N_int=10;


dt=T_max/N_Int;



for k=0;N_Int-1
    b=solver_fem(...);
    u_k_t= (A-B*dt) .... ;% teoria
    u_k=u_k_t;
end

    