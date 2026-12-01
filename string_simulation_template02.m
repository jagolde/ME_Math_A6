function string_simulation_template02()
    close all
    num_masses = 4;
    total_mass = 150;
    tension_force = total_mass*9.81;
    string_length = 50;
    damping_coeff = 0.001;
    dx = string_length/(num_masses+1);
    amplitude_Uf = 0.1;
    %omega_Uf = pi;

    %generate the struct
    string_params = struct();
    string_params.n = num_masses;
    string_params.M = total_mass;
    
    string_params.Tf = tension_force;
    string_params.L = string_length;
    string_params.c = damping_coeff;
    string_params.dx = dx;


    [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
    [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
    omega_r_list = sqrt(lambda_mat);
    omega_r = omega_r_list(1);
    Ur = Ur_mat(:, 1);




    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);
    Uf_func = @(t_in) amplitude_Uf*cos(omega_r*t_in);
    dUfdt_func = @(t_in) -omega_r*amplitude_Uf*sin(omega_r*t_in);

    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;


    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

    %initial conditions
    U0 = zeros(num_masses, 1);
    dUdt0 = zeros(num_masses, 1);
    V0 = [U0;dUdt0];
    tlist = linspace(1, 30, 300);
    %run the integration
    [tlist, Vlist] = ode45(my_rate_func,tlist,V0);
    figure;
    for i = 1:length(tlist)
        clf;
        title('Vibrating String Animation', 'Interpreter','Latex')
        xlabel('X Position (-)', 'Interpreter','Latex')
        ylabel('Y Position (-)', 'Interpreter','Latex')
        
        
        x_vals = zeros(num_masses+2, 1);
        y_vals = zeros(num_masses+2, 1);
        x_vals(1) = 0;
        y_vals(1) = 0.5;
        x_vals(end) = string_length;
        y_vals(end) = Uf_func(i);
        for j = 1:num_masses
            x = dx*j;
            x_vals(j+1) = x;
            y = Vlist(i, j);
            y_vals(j+1) = y;
            hold on
            plot(x, y, 'ro', Markersize=5, MarkerFaceColor='r')
        end
        subplot(2, 1, 1)
        plot(x_vals, y_vals, 'k', linewidth=2)
        ylim([-10 10])
        xlim([0 string_length])

        subplot(2, 1, 2)
        plot(x_vals(2:end-1), Ur)
        drawnow;
    end

end