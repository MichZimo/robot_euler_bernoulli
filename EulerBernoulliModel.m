classdef EulerBernoulliModel

    properties
        % Geometry & material
        L  = 0.0037          % length (m)
        h  = 185e-6          % thickness (m)
        w  = 0.0015          % width (m)
        beta_R_degree = 45   % beta_R in degrees 
        beta_R_radians       % beta_R in radians

        E  = 8.45e4;         % Young's modulus (Pa)
        m_magnitude = 62000; % Magnetization (A/m)

        % Derived quantities
        A                    % Cross-sectional area (m^2)
        I                    % Second moment of area (m^4)
        omega_s              % Spatial angular frequency (2π/L)
        x_points             % Discretization of s element of [0,L]
        ds                   % Step size in s
    end

    methods
        %% -------- Constructor for derived quantities-------------------------------------------------
        function obj = EulerBernoulliModel()
            obj.A = obj.h * obj.w;
            obj.I = obj.w * obj.h^3 / 12;
            obj.omega_s = 2*pi / obj.L;
            obj.beta_R_radians = deg2rad(obj.beta_R_degree);
            N = 100;
            obj.x_points = linspace(0, obj.L, N);
            obj.ds = obj.L / (N - 1);
        end

        %% -------- Magnetization & torque density -----------------------------
        function m = magnetization(obj, s)
            % m(s) = m [cos(omega_s s + beta_R); sin(omega_s s + beta_R); 0] 
            phi = obj.omega_s * s + obj.beta_R_radians;
            m = obj.m_magnitude * [cos(phi); sin(phi); 0];
        end

        function R = rotation_matrix(~, theta)
            % R(theta): rotation about z-axis
            R = [cos(theta), -sin(theta), 0;
                 sin(theta),  cos(theta), 0;
                 0,           0,          1];
        end

        function tau_m = tau_m(obj, s, theta, B_vec)
            % tau_m(s) = e_z · ( R(theta) m(s) × B )
            m0 = obj.magnetization(s);
            R  = obj.rotation_matrix(theta);
            mR = R * m0;
            cp = cross(mR, B_vec);
            tau_m = cp(3);
        end

        %% -------- ODE for large deflection -----------------------------------
        function dyds = fode(obj, s, y, B_vec)
            % y = [theta; kappa],  kappa = dtheta/ds
            theta = y(1);
            kappa = y(2);

            tau = obj.tau_m(s, theta, B_vec);
            d2theta = -tau * obj.A / (obj.E * obj.I);    

            dyds = [kappa;
                    d2theta];
        end

        function res = bcfcn(~, ya, yb)
            % Free-free BCs: dtheta/ds(0) = dtheta/ds(L) = 0   
            res = [ya(2);
                   yb(2)];
        end

        %% -------- Initial guesses for large deflection -----------------------
        function g = guess_large(obj, s, shapeType)

            switch upper(shapeType)
                case 'C'
                    % C-shape: monotone bending with same-sign curvature
                    % theta(0)=0, theta(L)≈positive, kappa>0 inside 
                    amp = 1.0;  % rad
                    theta_guess = amp * (1 - cos(pi * s / obj.L));   % 0 -> 2amp
                    kappa_guess = amp * (pi/obj.L) * sin(pi * s / obj.L);

                case 'V'
                    % V-shape: roughly symmetric "V" with zero angle mid-body
                    % Arms bent up, center lowest
                    amp = 1.0; % rad
                    % Symmetric about mid-length; theta≈0 in center, +-amp at ends.
                    theta_guess = amp * sin(2*pi * (s/obj.L - 0.5)) / 2;
                    kappa_guess = amp * (2*pi/obj.L) * cos(2*pi*(s/obj.L - 0.5))/2;

                otherwise
                    error('shapeType must be ''C'' or ''V''.');
            end

            g = [theta_guess; kappa_guess];
        end

        %% -------- Geometry conversion ----------------------------------------
        function [x_shape, y_shape] = theta_to_xy(obj, theta_vals)
            % Integrate dx/ds = cos theta, dy/ds = sin theta
            N = numel(theta_vals);
            x_shape = zeros(1, N);
            y_shape = zeros(1, N);

            for i = 2:N
                x_shape(i) = x_shape(i-1) + cos(theta_vals(i)) * obj.ds;
                y_shape(i) = y_shape(i-1) + sin(theta_vals(i)) * obj.ds;
            end
        end

        %% -------- Net magnetization ----------------------------------
        function Mnet = M_net(obj, theta_vals)
            Mnet = [0; 0; 0];
            for i = 1:numel(obj.x_points)
                s = obj.x_points(i);
                R = obj.rotation_matrix(theta_vals(i));
                m = obj.magnetization(s);
                Mnet = Mnet + R*m * obj.A * obj.ds;
            end
        end

        %% -------- Plot large-deflection shapes -------------------------------
        function plot_large_shape(~, x_shape, y_shape, labelStr)
            x_mm = x_shape * 1e3;
            y_mm = y_shape * 1e3;
            z_mm = zeros(size(x_mm));

            figure('Name',['Shape ' labelStr]);
            tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

            % 2D XY projection
            nexttile;
            plot(x_mm, y_mm, 'r-', 'LineWidth', 2); hold on;
            plot(x_mm(1),   y_mm(1),   'go','MarkerFaceColor','g');
            plot(x_mm(end), y_mm(end), 'mo','MarkerFaceColor','m');
            axis equal; grid on;
            xlabel('x (mm)'); ylabel('y (mm)');
            title([labelStr ' (2D projection)']);
            legend('Centerline','Base','Tip','Location','best');

            % 3D view to see orientation
            nexttile;
            plot3(x_mm, y_mm, z_mm, 'r-', 'LineWidth', 2); hold on;
            plot3(x_mm(1),   y_mm(1),   0, 'go','MarkerFaceColor','g');
            plot3(x_mm(end), y_mm(end), 0, 'mo','MarkerFaceColor','m');
            axis equal; grid on;
            xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
            view(35,20);
            title([labelStr ' (3D, z=0)']);
        end

        %% -------- SIN CHANGE ANIMATOR -----------------------------------
        function animation_sine(obj)
            close all 
            axis tight manual 
            v = VideoWriter('sine_shape_change.avi'); 
            v.FrameRate = 2;
            open(v); 

            alpha_deg = obj.beta_R_degree + 90; % Degree for sine shape
            alpha = deg2rad(alpha_deg);
            beta  = deg2rad(obj.beta_R_degree);
            w_cos = cos(alpha - beta);           
            w_sin = cos(alpha - (beta + pi/2));  
            x = obj.x_points;

            figure('Name','Small-deflection');
            for B_T = 0:0.0005:0.005 % Magnitude in Tesla (0 to 0.005)
                C = obj.m_magnitude * obj.A * obj.L^3 * B_T / ...
                    (8*pi^3 * obj.E * obj.I);
                y_shape = C * ( w_cos * cos(2*pi*x/obj.L) + ...
                    w_sin * sin(2*pi*x/obj.L) );

                % Plotting and animation
                hPlot = plot(x*1e3, y_shape*1e3, 'b-', 'LineWidth', 2);
                    set(hPlot, 'YData', y_shape*1e3);
                grid on; axis equal;
                xlabel('x (mm)'); ylabel('y (mm)');
                title(sprintf('Small-deflection: Sine-shape, B=%.1f mT, \\alpha=%.1f^\\circ', ...
                    B_T*1000, alpha_deg));
                frame = getframe(gcf); 
                writeVideo(v, frame); pause(0.5);
            end
            close(v); 
        end

        %% -------- SMALL-DEFLECTION SOLVER -----------------------------------
        function [x_shape, y_shape, theta_vals] = solve_small(obj, alpha_deg, B_mT)
            % alpha_deg : direction of B in local xy frame (deg)
            % B_mT      : magnitude (mT)

            B_T = B_mT * 1e-3; % Conversion of mT to Tesla

            % Coefficient C
            C = obj.m_magnitude * obj.A * obj.L^3 * B_T / ...
                (8*pi^3 * obj.E * obj.I);

            % Principal directions:
            %   e1: [cos beta_R, sin beta_R]   -> cosine mode 
            %   e2: [-sin beta_R, cos beta_R]  -> sine mode   
            alpha = deg2rad(alpha_deg);
            beta  = obj.beta_R_radians;

            % Projections of B onto principal directions 
            w_cos = cos(alpha - beta);           % along e1
            w_sin = cos(alpha - (beta + pi/2));  % along e2

            x = obj.x_points;
            y_shape = C * ( w_cos * cos(2*pi*x/obj.L) + ...
                            w_sin * sin(2*pi*x/obj.L) );

            % Approximate theta ≈ dy/dx (small deflection)
            dy = gradient(y_shape, obj.ds);
            theta_vals = atan2(dy, ones(size(dy)));  % ca. dy/dx

            x_shape = x;  % small deflection: s = x

            % Plotting
            figure('Name','Small-deflection');
            plot(x*1e3, y_shape*1e3, 'b-', 'LineWidth', 2);
            grid on; axis equal;
            xlabel('x (mm)'); ylabel('y (mm)');
            title(sprintf('Small-deflection, B=%.1f mT, \\alpha=%.1f^\\circ', ...
                          B_mT, alpha_deg));
        end

        %% -------- LARGE-DEFLECTION C / V SOLVER -----------------------------
        function [x_shape, y_shape, theta_vals] = solve_large(obj, B_mT, shapeType)
            % B_mT     : field magnitude (mT)
            % shapeType: 'C' or 'V'
            %
            %   V-shape:  B || +[cos beta_R, sin beta_R, 0]^T
            %   C-shape:  B || -[cos beta_R, sin beta_R, 0]^T

            B_T = B_mT * 1e-3;

            e1 = [cosd(obj.beta_R_degree); sind(obj.beta_R_degree); 0];

            switch upper(shapeType)
                case 'V'
                    B_vec = +B_T * e1;
                    labelStr = sprintf('V-Shape (B=%.1f mT)', B_mT);
                case 'C'
                    B_vec = -B_T * e1;
                    labelStr = sprintf('C-Shape (B=%.1f mT)', B_mT);
                otherwise
                    error('shapeType must be ''C'' or ''V''.');
            end

            % Continuation in |B| for robustness
            xmesh = linspace(0, obj.L, 120);
            sol = bvpinit(xmesh, @(s) obj.guess_large(s, shapeType));
            opts = bvpset('RelTol',1e-5,'AbsTol',1e-7,'NMax',8000);

            nsteps = 12;
            B_list = linspace(1e-4, B_T, nsteps);

            for k = 1:nsteps
                Bk_vec = (B_list(k)/B_T) * B_vec;
                sol = bvp4c(@(s,y) obj.fode(s, y, Bk_vec), ...
                            @(ya,yb) obj.bcfcn(ya,yb), ...
                            sol, opts);
            end

            % Evaluate on s-grid
            s_grid = obj.x_points;
            sol_vals   = deval(sol, s_grid);
            theta_vals = sol_vals(1,:);

            % Convert to centerline coordinates
            [x_shape, y_shape] = obj.theta_to_xy(theta_vals);

            % Plotting
            obj.plot_large_shape(x_shape, y_shape, labelStr);

            tipx = x_shape(end)*1e3;
            tipy = y_shape(end)*1e3;
            fprintf('%s tip: (%.3f mm, %.3f mm)\n', shapeType, tipx, tipy);

            Mnet = obj.M_net(theta_vals);
            phiM = atan2d(Mnet(2), Mnet(1));
            fprintf('|M_net| = %.3e, angle in xy = %.1f°\n\n', ...
               norm(Mnet(1:2)), phiM);
        end
    end
end