function string_simulation_template04_modal_analysis()
    close all
    num_masses = 300;
    total_mass = 150;
    tension_force = total_mass*9.81;
    string_length = 50;
    damping_coeff = 0;
    dx = string_length/(num_masses+1);
    A_amplitude_Uf = 0.1;
    B = 0.1;
    D = 0.1;
    E = 0.1;
    omega_Uf = pi;

    %generate the struct
    string_params = struct();
    string_params.n = num_masses;
    string_params.M = total_mass;
    
    string_params.Tf = tension_force;
    string_params.L = string_length;
    string_params.c = damping_coeff;
    string_params.dx = dx;
    
    %pulse params
    w = .5; % pulse width 
    h = .2; % pulse heigt
    density = string_params.M / string_params.L; % string density
    c =  sqrt(string_params.Tf/density);  % pulse speed
 

    [M_mat,K_mat] = construct_2nd_order_matrices(string_params);
    [Ur_mat,lambda_mat] = eig(K_mat,M_mat);
    omega_r_list = sqrt(lambda_mat);
    % omega_r = omega_r_list(3);
    % Ur = Ur_mat(:, 3);
    
    
    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);
    Uf_func = @(t_in)
    dUfdt_func = @(t_in) 

    string_params.Uf_func = Uf_func;
    string_params.dUfdt_func = dUfdt_func;


    %load string_params into rate function
    my_rate_func = @(t_in,V_in) string_rate_func01(t_in,V_in,string_params);

    %initial conditions
    U0 = zeros(num_masses, 1);
    dUdt0 = zeros(num_masses, 1);
    V0 = [U0;dUdt0];
    tlist = linspace(0, 20, 500);
    %run the integration
    [tlist, Vlist] = ode45(my_rate_func,tlist,V0);


    x_unfold = min(string_length - c*tlist + 0.5*w*c, string_length);
    x_marker = string_length - abs(mod(x_unfold, 2*string_length) - string_length);
    
    figure;
    for i = 1:length(tlist)
        clf;
        hold on
        title('String Wave Animation', 'Interpreter','Latex')
        xlabel('X Position (-)', 'Interpreter','Latex')
        ylabel('Y Position (-)', 'Interpreter','Latex')
        
        
        x_vals = zeros(num_masses+2, 1);
        y_vals = zeros(num_masses+2, 1);
        x_vals(1) = 0;
        y_vals(1) = 0;
        x_vals(end) = string_length;
        y_vals(end) = Uf_func(tlist(i));
        
        
        for j = 1:num_masses
            x = dx*j;
            x_vals(j+1) = x;
            y = Vlist(i, j);
            y_vals(j+1) = y;
        end
        plot(x_vals, y_vals, 'ro', Markersize=5, MarkerFaceColor='r')
        plot(x_vals, y_vals, 'k', linewidth=2)
        ylim([-.25 .25])
        xlim([0 string_length])
        
        plot([x_marker(i) x_marker(i)], [-.25 .25], 'b--', 'LineWidth', 1.5)   % predicted pulse position
       
        drawnow;
    end


end



