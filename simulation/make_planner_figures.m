function output_directory = make_planner_figures(output_directory)
%MAKE_PLANNER_FIGURES Trajectory-generation figures in the style used in the paper.
%   Panels (a) and (b) show the generated trajectory: the
%   three-dimensional path with the obstacles and the body frames, and the
%   four position components against time.  Panel (c) reports speed, thrust
%   and heading rate against their bounds.  Each panel is written as a vector
%   PDF and a 300-dpi PNG.

arguments
    output_directory (1,1) string = ""
end

root = fileparts(mfilename('fullpath'));
planner_results = fullfile(root,'..','planner','results');
if output_directory == ""
    output_directory = fullfile(root,'..','figures');
end
if ~isfolder(output_directory)
    mkdir(output_directory);
end

previous_defaults = struct( ...
    'axes_font',get(groot,'DefaultAxesFontName'), ...
    'text_font',get(groot,'DefaultTextFontName'), ...
    'legend_font',get(groot,'DefaultLegendFontName'), ...
    'axes_font_size',get(groot,'DefaultAxesFontSize'), ...
    'axes_box',get(groot,'DefaultAxesBox'));
restore_defaults = onCleanup(@() restore_groot(previous_defaults));

% Global setup.  The trajectory-generation figures use Times New
% Roman with boxed axes; the tracking figures use a different house style.
set(groot,'DefaultAxesFontName','Times New Roman');
set(groot,'DefaultTextFontName','Times New Roman');
set(groot,'DefaultLegendFontName','Times New Roman');
set(groot,'DefaultAxesFontSize',12);
set(groot,'DefaultAxesBox','on');

style = planner_style;
limits = planner_limits(fullfile(root,'..','data','derived_limits.csv'));

sphere_case = read_case(fullfile(planner_results,'sphere_trajectory_final.csv'));
wall_case = read_case(fullfile(planner_results,'wall_trajectory_final.csv'));

% The framed-wall trajectory is planned as two segments joined at the
% interface waypoint; split the sampled trajectory there so the two segments
% keep their own colours.
wall_split = nearest_sample_index(wall_case,[5;5;5]);

draw_path_figure(sphere_case,[],style,'sphere',output_directory, ...
    'Fig.6(a)');
draw_position_figure(sphere_case,[],style,output_directory, ...
    'Fig.6(b)');
draw_bound_figure(sphere_case,[],style,limits,output_directory, ...
    'Fig.6(c)');

draw_path_figure(wall_case,wall_split,style,'wall',output_directory, ...
    'Fig.7(a)');
draw_position_figure(wall_case,wall_split,style,output_directory, ...
    'Fig.7(b)');
draw_bound_figure(wall_case,wall_split,style,limits,output_directory, ...
    'Fig.7(c)');

fprintf('\nPLANNER FIGURES\n');
fprintf('figures written to %s\n',output_directory);
end

% ------------------------------------------------------------------------

function style = planner_style
style.segment_colors = {'#16a085','#145b7d'};
style.path_line_width = 2;
% Both obstacle scenes use the same body colour and material.
style.obstacle_color = '#6a89cc';
style.cylinder_color = '#4a69bd';
style.obstacle_alpha = 0.5;
style.component_colors = {'#fc5c65','#fed330','#2bcbba','#a55eea'};
style.bound_color = '#000000';
style.marker_fill = '#f6f5ec';
style.curve_width = 1.2;
style.path_position = [100 100 500 500];
style.component_position = [100 100 500 450];
style.label_font_size = 12;
style.font_size = 12;
% Keyframe counts: eleven for the sphere case,
% seven per segment for the framed-wall case.
style.showpoint_single = 11;
style.showpoint_segment = 7;
end

function limits = planner_limits(derived_limits_path)
table_data = readtable(derived_limits_path,'TextType','string');
limits.thrust_upper = pick_limit(table_data,"thrust_upper");
limits.thrust_lower = pick_limit(table_data,"thrust_lower");
limits.heading_rate = pick_limit(table_data,"yaw_rate_limit");
% The reporting bounds drawn on the speed panels.  They are tighter than the
% generator's own optimisation limits and are not read from derived_limits.csv,
% which carries no speed entry.
limits.horizontal_speed = 3.0;
limits.vertical_speed = 2.0;
end

function value = pick_limit(table_data,quantity)
mask = table_data.quantity == quantity;
assert(nnz(mask)==1,'derived_limits.csv must define %s exactly once.',quantity);
value = table_data.value(mask);
end

function trajectory = read_case(csv_path)
table_data = readtable(csv_path);
trajectory.t = table_data.t(:)';
trajectory.x = table_data.x(:)';
trajectory.y = table_data.y(:)';
trajectory.z = table_data.z(:)';
trajectory.vx = table_data.vx(:)';
trajectory.vy = table_data.vy(:)';
trajectory.vz = table_data.vz(:)';
trajectory.psi = table_data.psi(:)';
trajectory.psidot = table_data.psidot(:)';
trajectory.thrust = table_data.T_r(:)';
trajectory.horizontal_speed = hypot(trajectory.vx,trajectory.vy);
end

function index = nearest_sample_index(trajectory,point)
distance = hypot(hypot(trajectory.x-point(1),trajectory.y-point(2)), ...
    trajectory.z-point(3));
[~,index] = min(distance);
end

function ranges = segment_ranges(trajectory,split_index)
n = numel(trajectory.t);
if isempty(split_index)
    ranges = {1:n};
else
    ranges = {1:split_index,split_index:n};
end
end

function keyframes = keyframe_indices(range,showpoint)
n = numel(range);
step = max(1,floor(n/showpoint));
keyframes = range(2:step:(n-1));
end

function showpoint = showpoint_for(ranges,style)
if numel(ranges) == 1
    showpoint = style.showpoint_single;
else
    showpoint = style.showpoint_segment;
end
end

% ------------------------------------------------------------------------

function draw_path_figure(trajectory,split_index,style,scene, ...
        output_directory,figure_name)
figure_handle = figure('Color','w');
set(figure_handle,'Position',style.path_position);
hold on;

ranges = segment_ranges(trajectory,split_index);
for segment = 1:numel(ranges)
    range = ranges{segment};
    if numel(ranges) == 1
        display_name = 'Planned trajectory';
    else
        display_name = sprintf('Segment %d',segment);
    end
    plot3(trajectory.x(range),trajectory.y(range),trajectory.z(range), ...
        'LineWidth',style.path_line_width, ...
        'Color',style.segment_colors{segment},'DisplayName',display_name);
end

draw_obstacles(scene,style);

text(trajectory.x(1),trajectory.y(1)+0.5,trajectory.z(1)+0.5,'Start', ...
    'FontSize',style.label_font_size,'FontName','Times New Roman', ...
    'Color','k','HorizontalAlignment','center','VerticalAlignment','bottom');
text(trajectory.x(end),trajectory.y(end)+1,trajectory.z(end)+1,'Goal', ...
    'FontSize',style.label_font_size,'FontName','Times New Roman', ...
    'Color','k','HorizontalAlignment','center','VerticalAlignment','top');

showpoint = showpoint_for(ranges,style);
for segment = 1:numel(ranges)
    for index = keyframe_indices(ranges{segment},showpoint)
        draw_body_frame([trajectory.x(index);trajectory.y(index); ...
            trajectory.z(index)],rotation_about_z(trajectory.psi(index)),1);
    end
end

axis equal;
grid on;
view(3);
xlabel('X (m)');
ylabel('Y (m)');
zlabel('Z (m)');
set(gca,'FontSize',style.font_size);
export_figure(figure_handle,output_directory,figure_name);

writetable(table(trajectory.t(:),trajectory.x(:),trajectory.y(:), ...
    trajectory.z(:),trajectory.psi(:), ...
    'VariableNames',{'t_s','x_m','y_m','z_m','psi_rad'}), ...
    fullfile(output_directory,figure_name+"_data.csv"));
end

function draw_position_figure(trajectory,split_index,style, ...
        output_directory,figure_name)
series = {trajectory.x,trajectory.y,trajectory.z,trajectory.psi};
labels = {'X (m)','Y (m)','Z (m)','\psi (rad)'};
names = {'x_m','y_m','z_m','psi_rad'};
ranges = segment_ranges(trajectory,split_index);
showpoint = showpoint_for(ranges,style);

figure_handle = figure('Color','w');
set(figure_handle,'Position',style.component_position);
for panel = 1:4
    subplot(4,1,panel);
    hold on;
    grid on;
    color = style.component_colors{panel};
    for segment = 1:numel(ranges)
        range = ranges{segment};
        % The heading channel is drawn without its end samples, which is how
        % the wrapped endpoints are left out.
        if panel == 4 && numel(range) > 2
            range = range(2:end-1);
        end
        plot(trajectory.t(range),series{panel}(range), ...
            'LineWidth',style.curve_width,'Color',color);
        keyframes = keyframe_indices(ranges{segment},showpoint);
        scatter(trajectory.t(keyframes),series{panel}(keyframes), ...
            'MarkerEdgeColor',color,'MarkerFaceColor',style.marker_fill);
    end
    ylabel(labels{panel});
    xlim([trajectory.t(1),trajectory.t(end)]);
    set(gca,'FontSize',style.font_size);
    if panel == 4
        xlabel('Time (s)');
    end
end
export_figure(figure_handle,output_directory,figure_name);

writetable(table(trajectory.t(:),series{1}(:),series{2}(:),series{3}(:), ...
    series{4}(:),'VariableNames',[{'t_s'},names]), ...
    fullfile(output_directory,figure_name+"_data.csv"));
end

function draw_bound_figure(trajectory,split_index,style,limits, ...
        output_directory,figure_name)
series = {trajectory.horizontal_speed,trajectory.vz,trajectory.thrust, ...
    trajectory.psidot};
labels = {'V_h (m/s)','V_z (m/s)','T_r (N)','$\dot{\psi}$ (rad/s)'};
names = {'horizontal_speed_mps','vz_mps','thrust_N','psidot_radps'};
bounds = {limits.horizontal_speed,limits.vertical_speed, ...
    limits.thrust_upper,limits.heading_rate};
symmetric = [false,true,false,true];
colors = style.component_colors([1,2,3,4]);
ranges = segment_ranges(trajectory,split_index);
showpoint = showpoint_for(ranges,style);

figure_handle = figure('Color','w');
set(figure_handle,'Position',style.component_position);
for panel = 1:4
    subplot(4,1,panel);
    hold on;
    grid on;
    color = colors{panel};
    for segment = 1:numel(ranges)
        range = ranges{segment};
        if panel == 4 && numel(range) > 2
            range = range(2:end-1);
        end
        plot(trajectory.t(range),series{panel}(range), ...
            'LineWidth',style.curve_width,'Color',color);
        keyframes = keyframe_indices(ranges{segment},showpoint);
        scatter(trajectory.t(keyframes),series{panel}(keyframes), ...
            'MarkerEdgeColor',color,'MarkerFaceColor',style.marker_fill);
    end
    yline(bounds{panel},'--','Color',style.bound_color, ...
        'LineWidth',style.curve_width);
    if symmetric(panel)
        yline(-bounds{panel},'--','Color',style.bound_color, ...
            'LineWidth',style.curve_width);
    end
    if panel == 4
        ylabel(labels{panel},'Interpreter','latex');
        xlabel('Time (s)');
    else
        ylabel(labels{panel});
    end
    xlim([trajectory.t(1),trajectory.t(end)]);
    set(gca,'FontSize',style.font_size);
end
export_figure(figure_handle,output_directory,figure_name);

n = numel(trajectory.t);
bound_table = table(trajectory.t(:),series{1}(:),series{2}(:),series{3}(:), ...
    series{4}(:),repmat(bounds{1},n,1),repmat(bounds{2},n,1), ...
    repmat(bounds{3},n,1),repmat(bounds{4},n,1), ...
    'VariableNames',[{'t_s'},names,{'horizontal_speed_bound_mps', ...
    'vertical_speed_bound_mps','thrust_bound_N','heading_rate_bound_radps'}]);
writetable(bound_table,fullfile(output_directory,figure_name+"_data.csv"));
end

% ------------------------------------------------------------------------

function draw_obstacles(scene,style)
switch scene
    case 'sphere'
        centers = [8,8,5;2,1,3;8,1.5,7;2,9,4]';
        radii = [1.5,2.5,1.8,2.0];
        [unit_x,unit_y,unit_z] = sphere(100);
        for index = 1:numel(radii)
            handle = surf(centers(1,index)+unit_x*radii(index), ...
                centers(2,index)+unit_y*radii(index), ...
                centers(3,index)+unit_z*radii(index), ...
                'FaceColor',style.obstacle_color,'EdgeColor','none');
            alpha(handle,style.obstacle_alpha);
            if index == 1
                light('Position',[100 100 100],'Style','infinite');
                lighting gouraud;
                shading interp;
            end
            apply_obstacle_material(handle,style.obstacle_color);
        end
        [theta,z_grid] = meshgrid(linspace(0,2*pi,100),linspace(0,10,100));
        handle = surf(5+2*cos(theta),5+2*sin(theta),z_grid, ...
            'FaceColor',style.cylinder_color,'EdgeColor','none');
        alpha(handle,style.obstacle_alpha);
        apply_obstacle_material(handle,style.cylinder_color);
    case 'wall'
        primitives = [5,5,1.5,1,6.5,1.5;5,1,5.5,1,2.5,5.5; ...
            5,10,5.5,1,1.5,5.5;5,5,8.5,1,6.5,2.5];
        for index = 1:size(primitives,1)
            center = primitives(index,1:3);
            half_size = primitives(index,4:6);
            handle = draw_cuboid(center-half_size,center+half_size, ...
                style.obstacle_color,style.obstacle_alpha);
            if index == 1
                light('Position',[100 100 100],'Style','infinite');
                lighting gouraud;
                shading interp;
            end
            apply_obstacle_material(handle,style.obstacle_color);
        end
end
end

function apply_obstacle_material(handle,color)
set(handle,'FaceColor',color,'AmbientStrength',0.6, ...
    'DiffuseStrength',0.5,'SpecularStrength',0.2,'SpecularExponent',20, ...
    'HandleVisibility','off');
end

function handle = draw_cuboid(lower_corner,upper_corner,color,alpha_value)
[grid_x,grid_y,grid_z] = ndgrid( ...
    [lower_corner(1) upper_corner(1)], ...
    [lower_corner(2) upper_corner(2)], ...
    [lower_corner(3) upper_corner(3)]);
vertices = [grid_x(:),grid_y(:),grid_z(:)];
faces = [1 2 4 3;5 6 8 7;1 2 6 5;3 4 8 7;1 3 7 5;2 4 8 6];
handle = patch('Vertices',vertices,'Faces',faces,'FaceColor',color, ...
    'FaceAlpha',alpha_value,'EdgeColor','none');
end

function draw_body_frame(origin,attitude,arrow_length)
axes_colors = {'#d71345','#1d953f','#009ad6'};
for axis_index = 1:3
    unit = zeros(3,1);
    unit(axis_index) = 1;
    direction = arrow_length*attitude*unit;
    quiver3(origin(1),origin(2),origin(3), ...
        direction(1),direction(2),direction(3), ...
        'Color',axes_colors{axis_index},'LineWidth',1.5, ...
        'HandleVisibility','off');
end
scatter3(origin(1),origin(2),origin(3),'k','filled', ...
    'HandleVisibility','off');
end

function matrix = rotation_about_z(angle)
matrix = [cos(angle) -sin(angle) 0;sin(angle) cos(angle) 0;0 0 1];
end

function export_figure(figure_handle,output_directory,figure_name)
%EXPORT_FIGURE Write one figure as a vector PDF and a raster PNG.
exportgraphics(figure_handle, ...
    fullfile(output_directory,figure_name+".pdf"), ...
    'ContentType','vector','BackgroundColor','white');
exportgraphics(figure_handle, ...
    fullfile(output_directory,figure_name+".png"), ...
    'Resolution',300,'BackgroundColor','white');
end

function restore_groot(previous_defaults)
set(groot,'DefaultAxesFontName',previous_defaults.axes_font);
set(groot,'DefaultTextFontName',previous_defaults.text_font);
set(groot,'DefaultLegendFontName',previous_defaults.legend_font);
set(groot,'DefaultAxesFontSize',previous_defaults.axes_font_size);
set(groot,'DefaultAxesBox',previous_defaults.axes_box);
end
