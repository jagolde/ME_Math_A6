function string_simulation_template03()
    close all
    num_masses = 300;
    total_mass = 150;
    tension_force = total_mass*9.81;
    string_length = 50;
    damping_coeff = 0;
    dx = string_length/(num_masses+1);
    % amplitude_Uf = 0.1;
    % omega_Uf = pi;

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
 
    
    
    %list of x points (including the two endpoints)
    xlist = linspace(0,string_length,num_masses+2);
    Uf_func = @(t_in) b_spline_pulse(t_in,w,h);
    dUfdt_func = @(t_in) b_spline_pulse_derivative(t_in,w,h);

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



%triangle pulse function
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: pulse evaluated at t
function res = triangle_pulse(t,w,h)
    t = t*(2/w);
    res = 1-min(1*abs(t-1),1);
    res = h*res;
end
%triangle pulse function (derivative)
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: derivative of pulse evaluated at t
function res = triangle_pulse_derivative(t,w,h)
    t = t*(2/w);
    res = -sign(t-1).*(abs(t-1)<1);
    res = (2*h/w)*res;
end


%b-spline pulse function
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: pulse evaluated at t
function res = b_spline_pulse(t,w,h)
    t = 4*t/w;
    b3 = (0<=t).*(t<1).*(t.^3)/4;
    t = t-1;
    b2 = (0<=t).*(t<1).*(-3*t.^3+3*t.^2+3*t+1)/4;
    t = t-1;
    b1 = (0<=t).*(t<1).*(3*t.^3-6*t.^2+4)/4;
    t = t-1;
    b0 = (0<=t).*(t<1).*(-t.^3+3*t.^2-3*t+1)/4;
    res = h*(b0+b1+b2+b3);
end
%b-spline pulse function (derivative)
%INPUTS:
%t: current time
%w: width of pulse (starts at t=0, ends at t=h)
%h: height of pulse
%OUTPUTS:
%res: derivative of pulse evaluated at t
function res = b_spline_pulse_derivative(t,w,h)
    t = 4*t/w;
    b3 = (0<=t).*(t<1).*(3*t.^2)/4;
    t = t-1;
    b2 = (0<=t).*(t<1).*(-9*t.^2+6*t+3)/4;
    t = t-1;
    b1 = (0<=t).*(t<1).*(9*t.^2-12*t)/4;
    t = t-1;
    b0 = (0<=t).*(t<1).*(-3*t.^2+6*t-3)/4;
    res = (4*h/w)*(b0+b1+b2+b3);
end