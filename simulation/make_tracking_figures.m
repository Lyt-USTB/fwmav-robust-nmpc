function output_directory = make_tracking_figures(summary_path, ...
        output_directory)
%MAKE_TRACKING_FIGURES Four-scenario tracking figures in the style used in the paper.
%   For each scenario this produces four panels: (a) the three-dimensional
%   trajectory with the obstacles and the speed coloring, (b) the position
%   and attitude histories, (c) the velocity and angular-velocity histories,
%   and (d) the tracking error.  Each panel is written as a vector PDF and a
%   300-dpi PNG.

arguments
    summary_path (1,1) string
    output_directory (1,1) string = ""
end

root = fileparts(mfilename('fullpath'));
if output_directory == ""
    output_directory = fullfile(root,'..','figures');
end
if ~isfolder(output_directory)
    mkdir(output_directory);
end

previous_defaults = struct( ...
    'axes_font',get(groot,'defaultAxesFontName'), ...
    'text_font',get(groot,'defaultTextFontName'), ...
    'axes_font_size',get(groot,'defaultAxesFontSize'), ...
    'line_width',get(groot,'defaultLineLineWidth'), ...
    'axes_line_width',get(groot,'defaultAxesLineWidth'));
restore_defaults = onCleanup(@() restore_groot(previous_defaults));

set(groot,'defaultAxesFontName','Arial');
set(groot,'defaultTextFontName','Arial');
set(groot,'defaultAxesFontSize',12);
set(groot,'defaultLineLineWidth',1.5);
set(groot,'defaultAxesLineWidth',1.2);
set(groot,'defaultAxesFontWeight','normal');
set(groot,'defaultTextFontWeight','normal');

style = tracking_style;
summary = readtable(summary_path,'TextType','string','Encoding','UTF-8');
% The table names each run by file name; they belong to the folder it is in.
summary_folder = fileparts(char(summary_path));
if isempty(summary_folder)
    summary_folder = pwd;
end
% Ordered as the paper numbers them: the two obstacle scenes first, then the
% two free-space maneuvers.
scenarios = ["sphere","wall","figure8","spiral"];
figure_numbers = ["Fig.8","Fig.9","Fig.10","Fig.11"];

report_rows = strings(0,1);
for scene_index = 1:numel(scenarios)
    scenario = scenarios(scene_index);
    stem = figure_numbers(scene_index);
    records = load_scenario_records(summary,summary_folder,scenario,style);
    draw_trajectory_figure(records,style,scenario,output_directory, ...
    stem+"(a)");
    draw_state_figure(records,style,'position',output_directory, ...
    stem+"(b)");
    draw_state_figure(records,style,'velocity',output_directory, ...
    stem+"(c)");
    draw_error_figure(records,style,output_directory, ...
    stem+"(d)");
    for index = 1:numel(records)
        report_rows(end+1) = sprintf( ...
            '%-8s %-8s full RMS %.12g (recorded %.12g), evaluated RMS %.12g', ...
            scenario,records(index).controller,records(index).full_rmse, ...
            records(index).recorded_rmse,records(index).plotted_rmse); %#ok<AGROW>
    end
end

fprintf('\nTRACKING FIGURES\n');
fprintf('%s\n',report_rows{:});
fprintf('figures written to %s\n',output_directory);
end

% ------------------------------------------------------------------------

function style = tracking_style
% NPG palette.  PID is drawn in purple; the marker purple is deliberately a
% different shade so lines and markers cannot be confused.
style.algorithms = ["PID","MPC","NMPC","DOBNMPC"];
style.display_names = ["PID","MPC","NMPC","DOB-NMPC"];
style.colors = ["#8E44AD","#4FAF79","#2E67A4","#E64B35"];
style.marker_purple = '#9A18E9';
style.reference_color = '#000000';
% Color maps run from light to dark, one per controller.
style.colormaps = {'purples','summer','winter','autumn'};
% PID takes the outermost color bar and the proposed controller the
% innermost one.
style.colorbar_x = [0.93,0.85,0.77,0.69];
style.speed_limit = 3.0;
style.main_axes_position = [0.08,0.12,0.58,0.8];
style.trajectory_position = [50,50,950,650];
style.state_position = [100,100,1000,700];
style.error_position = [100,100,1000,500];
style.plot_seed = 31031;
% The prediction horizon reaches past the end of the reference over the last
% N_p control steps, so the closing window is excluded from every reported
% quantity, identically for all four controllers.
style.trim_tail_steps = 20;
style.error_limit = 1.0;
style.font_size = 12;
style.wind_color = [0.93 0.76 0.45];
style.wind_alpha = 0.2;
% Obstacle rendering matches the trajectory-generation figures.
style.obstacle_color = '#6a89cc';
style.cylinder_color = '#4a69bd';
style.obstacle_alpha = 0.5;
% The open-wall obstacle is rendered with a harder specular material and a
% nearer light source than the other obstacles.
style.box_specular_strength = 0.8;
style.box_specular_exponent = 25;
style.box_light_position = [10 10 10];
end

function records = load_scenario_records(summary,summary_folder,scenario,style)
records = struct('controller',{},'display',{},'time',{},'position',{}, ...
    'reference',{},'attitude',{},'attitude_reference',{},'velocity',{}, ...
    'velocity_reference',{},'rate',{},'speed',{},'yaw',{},'error',{}, ...
    'gust_window',{},'full_rmse',{},'recorded_rmse',{},'plotted_rmse',{});
for index = 1:numel(style.algorithms)
    controller = style.algorithms(index);
    mask = summary.scene == scenario ...
        & summary.controller == controller ...
        & double(summary.seed) == style.plot_seed;
    assert(nnz(mask)==1, ...
        'Expected exactly one %s/%s seed-%d row in the summary.', ...
        scenario,controller,style.plot_seed);
    row = summary(mask,:);
    loaded = load(char(fullfile(summary_folder,row.result_file(1))));
    if isfield(loaded,'result')
        run = loaded.result;
    else
        names = fieldnames(loaded);
        run = loaded.(names{1});
    end
    metric_state = metric_state_of(run);
    reference = run.reference_state;
    time = run.time(:)';
    full_error = vecnorm(metric_state(1:3,:)-reference(1:3,:),2,1);

    % Provenance guard: over the full window the plotted series must
    % reproduce the recorded metric exactly.
    record.full_rmse = sqrt(mean(full_error.^2));
    record.recorded_rmse = run.metrics.position_rmse_m;
    assert(abs(record.full_rmse-record.recorded_rmse) < 1e-9, ...
        'Plotted error does not reproduce the recorded RMSE for %s/%s.', ...
        scenario,controller);

    n = min([numel(time),size(metric_state,2),size(reference,2)]);
    n = max(1,n-style.trim_tail_steps);
    keep = 1:n;

    record.controller = controller;
    record.display = row.controller(1);
    record.time = time(keep);
    record.position = metric_state(1:3,keep);
    record.reference = reference(1:3,keep);
    record.velocity = metric_state(4:6,keep);
    record.velocity_reference = reference(4:6,keep);
    record.attitude = metric_state(7:9,keep);
    record.attitude_reference = reference(7:9,keep);
    record.rate = metric_state(10:12,keep);
    record.speed = sqrt(sum(metric_state(4:6,keep).^2,1));
    record.yaw = metric_state(9,keep);
    record.error = full_error(keep);
    record.plotted_rmse = sqrt(mean(record.error.^2));
    record.gust_window = gust_window_of(run);
    records(end+1) = record; %#ok<AGROW>
end
end

function metric_state = metric_state_of(run)
% The reported metrics are computed on the cycle-averaged state whenever it
% is recorded at the reference grid; the figures must use the same series.
if isfield(run,'averaged_state') && ...
        isequal(size(run.averaged_state),size(run.reference_state))
    metric_state = run.averaged_state;
else
    metric_state = run.state(1:12,:);
end
assert(size(metric_state,1)>=12, ...
    'Recorded state must carry at least twelve components.');
end

function window = gust_window_of(run)
window = [];
if isfield(run,'nonideal') && isstruct(run.nonideal) ...
        && isfield(run.nonideal,'gust_start_s') ...
        && isfield(run.nonideal,'gust_end_s')
    window = [run.nonideal.gust_start_s,run.nonideal.gust_end_s];
elseif isfield(run,'gust_window_s')
    window = double(run.gust_window_s(:))';
end
% A record without a gust window gets no band: inventing one would draw a
% disturbance interval onto a run that never had it.
end

% ------------------------------------------------------------------------

function draw_trajectory_figure(records,style,scenario,output_directory, ...
        figure_name)
figure_handle = figure('Name',sprintf('%s trajectory',scenario), ...
    'Position',style.trajectory_position,'Color','w');
ax_main = axes('Position',style.main_axes_position);
hold(ax_main,'on');
grid(ax_main,'on');

reference = records(1).reference;
plot3(reference(1,:),reference(2,:),reference(3,:), ...
    'Color',style.reference_color,'LineStyle','--','DisplayName','Reference');
plot3(reference(1,1),reference(2,1),reference(3,1),'o','MarkerSize',8, ...
    'MarkerFaceColor',style.marker_purple,'MarkerEdgeColor','none', ...
    'LineWidth',1,'DisplayName','Start');
plot3(reference(1,end),reference(2,end),reference(3,end),'p', ...
    'MarkerSize',14,'MarkerFaceColor',style.marker_purple, ...
    'MarkerEdgeColor','none','LineWidth',1,'DisplayName','End');

draw_tracking_obstacles(scenario,style);

number_of_steps = size(records(1).position,2);
downsample_rate = max(1,floor(number_of_steps/12));
downsamples = 1:downsample_rate:number_of_steps;

for index = 1:numel(records)
    record = records(index);
    map = controller_colormap(style.colormaps{index});
    colors = speed_to_truecolor(record.speed,map,style.speed_limit);
    surface([record.position(1,:);record.position(1,:)], ...
        [record.position(2,:);record.position(2,:)], ...
        [record.position(3,:);record.position(3,:)],colors, ...
        'facecol','none','edgecol','interp','linew',2.0, ...
        'HandleVisibility','off');
    % A legend proxy, because the true-color surface cannot carry one.
    plot3(NaN,NaN,NaN,'-','Color',style.colors(index),'LineWidth',2, ...
        'DisplayName',char(style.display_names(index)));
    if record.controller == "DOBNMPC"
        for sample = downsamples
            draw_body_frame(record.position(:,sample), ...
                rotation_about_z(record.yaw(sample)),0.4);
        end
    end
end

legend('Location','best','NumColumns',1,'EdgeColor','none', ...
    'FontSize',style.font_size);
xlabel('X [m]');
ylabel('Y [m]');
zlabel('Z [m]');
set(gca,'TickDir','in','Box','on','GridAlpha',0.15, ...
    'FontSize',style.font_size);
view(3);

for index = 1:numel(records)
    ax_hidden = axes('Position',[style.colorbar_x(index),0.15,0.01,0.7], ...
        'Visible','off'); %#ok<LAXES>
    colormap(ax_hidden,controller_colormap(style.colormaps{index}));
    clim(ax_hidden,[0,style.speed_limit]);
    color_bar = colorbar(ax_hidden,'Location','westoutside');
    color_bar.Position = [style.colorbar_x(index),0.15,0.015,0.7];
    color_bar.LineWidth = 1;
    color_bar.TickDirection = 'in';
    color_bar.Ticks = 0:1:style.speed_limit;
    color_bar.Label.String = sprintf('%s Speed [m/s]', ...
        style.display_names(index));
    color_bar.Label.FontSize = style.font_size;
    color_bar.FontSize = style.font_size;
    color_bar.Label.Rotation = 90;
    color_bar.Label.VerticalAlignment = 'top';
end

export_figure(figure_handle,output_directory,figure_name);
write_trajectory_data(records,output_directory,scenario);
end

function draw_state_figure(records,style,mode,output_directory, ...
        figure_name)
if mode == "position"
    left = 'position';
    right = 'attitude';
    left_reference = 'reference';
    right_reference = 'attitude_reference';
    left_labels = {'X [m]','Y [m]','Z [m]'};
    right_labels = {'\phi [deg]','\theta [deg]','\psi [deg]'};
    right_scale = 180/pi;
else
    left = 'velocity';
    right = 'rate';
    left_reference = 'velocity_reference';
    right_reference = '';
    left_labels = {'V_x [m/s]','V_y [m/s]','V_z [m/s]'};
    right_labels = {'p [deg/s]','q [deg/s]','r [deg/s]'};
    right_scale = 180/pi;
end

figure_handle = figure('Name',char(figure_name), ...
    'Position',style.state_position,'Color','w');
for row = 1:3
    subplot(3,2,2*row-1);
    hold on;
    grid on;
    plot(records(1).time,records(1).(left_reference)(row,:), ...
        'Color',style.reference_color,'LineStyle','--', ...
        'DisplayName','Reference');
    for index = 1:numel(records)
        plot(records(index).time,records(index).(left)(row,:), ...
            'Color',style.colors(index), ...
            'DisplayName',char(style.display_names(index)));
    end
    ylabel(left_labels{row});
    add_wind_patch(records(1).gust_window,style,row==1);
    apply_time_axis(row==3,style,records(1).time);
    if row == 1
        legend_handle = legend('Location','best', ...
            'NumColumns',numel(records)+1);
        set(legend_handle,'Color','none','EdgeColor','none', ...
            'FontSize',style.font_size);
    end

    subplot(3,2,2*row);
    hold on;
    grid on;
    if ~isempty(right_reference)
        plot(records(1).time, ...
            right_scale*records(1).(right_reference)(row,:), ...
            'Color',style.reference_color,'LineStyle','--', ...
            'HandleVisibility','off');
    end
    for index = 1:numel(records)
        plot(records(index).time, ...
            right_scale*records(index).(right)(row,:), ...
            'Color',style.colors(index),'HandleVisibility','off');
    end
    ylabel(right_labels{row});
    add_wind_patch(records(1).gust_window,style,false);
    apply_time_axis(row==3,style,records(1).time);
end
export_figure(figure_handle,output_directory,figure_name);
end

function draw_error_figure(records,style,output_directory, ...
        figure_name)
figure_handle = figure('Name',char(figure_name), ...
    'Position',style.error_position,'Color','w');
hold on;
grid on;
for index = 1:numel(records)
    plot(records(index).time,records(index).error, ...
        'Color',style.colors(index), ...
        'DisplayName',char(style.display_names(index)));
end
xlabel('Time [s]');
ylabel('Position Error [m]');
ylim([0,style.error_limit]);
yticks(0:0.2:style.error_limit);
xlim([records(1).time(1),records(1).time(end)]);
add_wind_patch(records(1).gust_window,style,true);
set(gca,'TickDir','in','Box','on','GridColor',[0.8 0.8 0.8], ...
    'GridAlpha',0.4,'FontSize',style.font_size);
legend_handle = legend('Location','best','NumColumns',numel(records));
set(legend_handle,'Color','none','EdgeColor','none', ...
    'FontSize',style.font_size);
export_figure(figure_handle,output_directory,figure_name);
end

function apply_time_axis(is_bottom_row,style,time)
set(gca,'TickDir','in','Box','on','GridColor',[0.8 0.8 0.8], ...
    'GridAlpha',0.4,'FontSize',style.font_size);
if nargin >= 3 && numel(time) > 1
    xlim([time(1),time(end)]);
end
if is_bottom_row
    xlabel('Time [s]');
end
end

function add_wind_patch(window,style,show_in_legend)
% The band is added after the data so that
% it spans the settled limits, is pushed behind every curve, and the limits
% are then locked.
if isempty(window) || any(~isfinite(window)) || window(2) <= window(1)
    return
end
limits = ylim;
if show_in_legend
    patch_handle = patch([window(1),window(2),window(2),window(1)], ...
        [limits(1) limits(1) limits(2) limits(2)],style.wind_color, ...
        'EdgeColor','none','FaceAlpha',style.wind_alpha, ...
        'DisplayName','Wind');
else
    patch_handle = patch([window(1),window(2),window(2),window(1)], ...
        [limits(1) limits(1) limits(2) limits(2)],style.wind_color, ...
        'EdgeColor','none','FaceAlpha',style.wind_alpha, ...
        'HandleVisibility','off');
end
uistack(patch_handle,'bottom');
ylim(limits);
end

% ------------------------------------------------------------------------

function values = trim_tail(values,trim_steps)
n = max(1,numel(values)-trim_steps);
values = values(1:n);
end

function draw_tracking_obstacles(scenario,style)
switch scenario
    case "sphere"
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
    case "wall"
        primitives = [5,5,1.5,1,6.5,1.5;5,1,5.5,1,2.5,5.5; ...
            5,10,5.5,1,1.5,5.5;5,5,8.5,1,6.5,2.5];
        for index = 1:size(primitives,1)
            center = primitives(index,1:3);
            half_size = primitives(index,4:6);
            handle = draw_cuboid(center-half_size,center+half_size, ...
                style.obstacle_color,style.obstacle_alpha);
            if index == 1
                light('Position',style.box_light_position, ...
                    'Style','infinite');
                lighting gouraud;
                shading interp;
            end
            set(handle,'FaceColor',style.obstacle_color, ...
                'AmbientStrength',0.6,'DiffuseStrength',0.5, ...
                'SpecularStrength',style.box_specular_strength, ...
                'SpecularExponent',style.box_specular_exponent, ...
                'FaceLighting','phong','HandleVisibility','off');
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

function colors = speed_to_truecolor(speed,map,speed_limit)
map_length = size(map,1);
normalized = speed/(speed_limit+1e-6);
index = round(normalized*(map_length-1))+1;
index = max(1,min(map_length,index));
rgb = map(index,:);
colors = zeros(2,numel(speed),3);
colors(1,:,:) = rgb;
colors(2,:,:) = rgb;
end

function map = controller_colormap(name)
% Every map is oriented light at zero speed and dark at the upper bound.
if strcmp(name,'purples')
    target = hex_to_rgb("#8E44AD");
    weight = linspace(0,1,256)';
    map = (1-weight).*[0.94 0.90 0.96]+weight.*target;
else
    map = flipud(feval(name,256));
end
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

function rgb = hex_to_rgb(hex_value)
text_value = char(hex_value);
if text_value(1) == '#'
    text_value(1) = [];
end
rgb = double([hex2dec(text_value(1:2)),hex2dec(text_value(3:4)), ...
    hex2dec(text_value(5:6))])/255;
end

function write_trajectory_data(records,output_directory,scenario)
rows = table;
for index = 1:numel(records)
    record = records(index);
    n = numel(record.time);
    rows = [rows;table(repmat(scenario,n,1), ...
        repmat(string(record.display),n,1),record.time(:), ...
        record.reference(1,:)',record.reference(2,:)',record.reference(3,:)', ...
        record.position(1,:)',record.position(2,:)',record.position(3,:)', ...
        record.speed(:),record.error(:), ...
        'VariableNames',{'scenario','controller','t_s','ref_x_m','ref_y_m', ...
        'ref_z_m','x_m','y_m','z_m','speed_mps','position_error_m'})]; %#ok<AGROW>
end
writetable(rows,fullfile(output_directory,scenario+"_trajectory_data.csv"));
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
set(groot,'defaultAxesFontName',previous_defaults.axes_font);
set(groot,'defaultTextFontName',previous_defaults.text_font);
set(groot,'defaultAxesFontSize',previous_defaults.axes_font_size);
set(groot,'defaultLineLineWidth',previous_defaults.line_width);
set(groot,'defaultAxesLineWidth',previous_defaults.axes_line_width);
end
