function [solution,stats,trace,qp_status,qp_records,log_path,exception_text] = ...
    call_sqp_solver(controller,solver_arguments,step_index)
%CALL_SQP_SOLVER Solve one SQP NLP and retain native diagnostics.
%
% CasADi's sqpmethod exposes the SQP iteration table and qpOASES messages
% through stdout rather than solver.stats().  A per-control-step diary keeps
% those messages local to the solve, allowing the closed-loop progress table
% to report the actual SQP iteration count and every QP subproblem status.

if nargin<3 || isempty(step_index) || ~isfinite(double(step_index))
    step_index = NaN;
end
solution = struct;
stats = struct;
trace = empty_sqp_trace();
qp_status = strings(0,1);
qp_records = empty_qp_records();
log_path = "";
exception_text = "";
logging_exception_text = "";
qp_ledger_mismatch = [NaN,NaN];

% Reset the optional callback recorder at the start of every solve, so each
% trace file holds exactly one control-step attempt.
reset_nlp_callback(controller);

is_sqp = isfield(controller,'solver_type') && ...
    strcmpi(string(controller.solver_type),'sqpmethod');
if ~is_sqp
    try
        solution = controller.solver(solver_arguments{:});
        stats = controller.solver.stats();
    catch exception
        exception_text = string(exception.message);
    end
    save_nlp_callback_trace(controller,step_index,"ipopt",solver_arguments,stats, ...
        empty_sqp_trace(),qp_status,qp_records,log_path,exception_text);
    return
end

if isfield(controller,'sqp_log_directory') && ...
        strlength(string(controller.sqp_log_directory))>0
    log_directory = char(controller.sqp_log_directory);
else
    log_directory = tempdir;
end
if ~isfolder(log_directory)
    mkdir(log_directory);
end
if isfield(controller,'sqp_log_prefix') && ...
        strlength(string(controller.sqp_log_prefix))>0
    prefix = char(controller.sqp_log_prefix);
else
    prefix = 'sqp';
end
if isfinite(double(step_index))
    log_path = string(fullfile(log_directory, ...
        sprintf('%s_step%03d.log',prefix,round(double(step_index)))));
else
    log_path = string(fullfile(log_directory,[prefix '_single.log']));
end
if isfile(char(log_path))
    delete(char(log_path));
end

% Runs are serial.  Turn off any inherited diary before opening the
% per-step file, so nothing earlier is mixed into the QP status record.
diary off;
diary(char(log_path));
try
    solution = controller.solver(solver_arguments{:});
    stats = controller.solver.stats();
catch exception
    exception_text = string(exception.message);
end
diary off;

% Log parsing is diagnostic only.  A malformed ledger must never discard the
% solver return or escape as a solver exception.
try
    [trace,qp_status,qp_records,log_meta] = parse_sqp_solver_log(char(log_path));
    log_text = fileread(char(log_path));
    failure_marker = ~isempty(regexpi(log_text, ...
        'QP\s+(?:NOT\s+SOLVED|FAILED|ERROR|UNSOLVED)|QP\s+SOLUTION\s+FAILED|ERROR:\s*Maximum number of working set recalculations|Maximum number of working set recalculations performed', ...
        'once'));
    % qpOASES omits the literal "QP SOLVED" line for some warm active-set
    % returns even though sqpmethod counts the subproblem and proceeds.
    if failure_marker || (strlength(exception_text)==0 && ...
            (isfield(stats,'n_call_QP') || isfield(stats,'iter_count')))
        if isfield(stats,'n_call_QP')
            expected_qp = double(stats.n_call_QP);
        elseif isfield(stats,'iter_count')
            expected_qp = double(stats.iter_count);
        else
            expected_qp = double(numel(regexp(log_text,'QP NO\.','match')));
        end
        if expected_qp<=0 && failure_marker
            expected_qp = max(1,numel(regexp(log_text,'QP NO\.','match')));
        end
        if expected_qp>0 && numel(qp_status)<expected_qp && failure_marker
            qp_status = [qp_status; repmat("QP FAILED", ...
                expected_qp-numel(qp_status),1)]; %#ok<AGROW>
        elseif expected_qp>0 && numel(qp_status)<expected_qp && ...
                strlength(exception_text)==0
            qp_status = repmat("QP SOLVED",expected_qp,1);
        end
    end
    % Keep the per-QP ledger aligned with the status vector.  Record the raw
    % parser lengths before any synthetic completion for diagnostics.
    qp_ledger_mismatch = [height(qp_records),numel(qp_status)];
    if height(qp_records)<numel(qp_status)
        old_count = height(qp_records);
        add_count = numel(qp_status)-old_count;
        native_start = old_count+1;
        synthetic = table((native_start:(native_start+add_count-1))', ...
            repmat("synthetic",add_count,1),qp_status(native_start:end), ...
            nan(add_count,1),repmat("status inferred from successful solver return", ...
            add_count,1), ...
            'VariableNames',qp_records.Properties.VariableNames);
        qp_records = [qp_records;synthetic]; %#ok<AGROW>
    end
    if qp_ledger_mismatch(1)~=qp_ledger_mismatch(2)
        % Preserve the parsed table and return the mismatch as diagnostics;
        % never force a table assignment with incompatible row counts.
    elseif height(qp_records)>0
        qp_records.status = qp_status(:);
    end

    % qrqp's default internal iteration limit is 1000, but its diary reports
    % the consumed count as max(iteration)+1, so 1001 when the limit is
    % reached, while still labelling the QP solved.  Treat a record at its
    % configured limit as a QP failure so the caller aborts the current SQP
    % attempt at once.  This is detection only: no QP backend, option or
    % iteration limit is touched here.
    qp_limit = warm_sqp_only_iteration_limit(controller);
    if isfinite(qp_limit) && height(qp_records)>0 && ...
            ismember('nwsr_consumed',qp_records.Properties.VariableNames)
        reached_limit = isfinite(qp_records.nwsr_consumed) & ...
            qp_records.nwsr_consumed>=qp_limit;
        if any(reached_limit)
            qp_records.status(reached_limit) = "QP FAILED";
            detail = string(qp_records.detail(reached_limit));
            qp_records.detail(reached_limit) = detail + ...
                "; iteration limit reached";
            if numel(qp_status)==height(qp_records)
                qp_status(reached_limit) = "QP FAILED";
            end
        end
        stats.warm_sqp_only_qp_limit = double(qp_limit);
        stats.warm_sqp_only_qp_limit_reached = find(reached_limit);
    else
        stats.warm_sqp_only_qp_limit = double(qp_limit);
        stats.warm_sqp_only_qp_limit_reached = zeros(0,1);
    end
catch logging_exception
    logging_exception_text = string(logging_exception.message);
    trace = empty_sqp_trace();
    qp_status = strings(0,1);
    qp_records = empty_qp_records();
    log_meta = empty_log_meta();
end
% Inspect CasADi's native iteration record before touching the diary, and
% never infer alpha_pr from a qpOASES or qrqp table column.  If the native
% field is absent, keep the complete raw numeric table with its exact
% header and data-row strings so it can be identified later.
[stats,trace] = attach_iteration_diagnostics(stats,trace,log_meta);
stats.logging_exception_text = logging_exception_text;
stats.qp_ledger_mismatch = qp_ledger_mismatch;
save_logging_diagnostic(log_path,step_index,logging_exception_text, ...
    qp_ledger_mismatch);
save_nlp_callback_trace(controller,step_index,"sqp",solver_arguments,stats, ...
    trace,qp_status,qp_records,log_path,exception_text);
if strlength(exception_text)==0 && strlength(logging_exception_text)==0 && ...
        isempty(fieldnames(stats))
    exception_text = "sqpmethod returned no statistics";
end
end

function limit = warm_sqp_only_iteration_limit(controller)
%WARM_SQP_ONLY_QP_ITERATION_LIMIT Return the existing per-QP limit only.
limit = NaN;
solver_name = "";
if isstruct(controller) && isfield(controller,'qp_solver')
    solver_name = lower(string(controller.qp_solver));
end
if solver_name=="qrqp"
    % CasADi qrqp's default is 1000.  An explicitly supplied diagnostic
    % max_iter is honoured as a read-only record of that existing setting.
    if isfield(controller,'qp_config') && isstruct(controller.qp_config) && ...
            isfield(controller.qp_config,'max_iter') && ...
            ~isempty(controller.qp_config.max_iter)
        limit = double(controller.qp_config.max_iter);
    else
        limit = 1000;
    end
elseif isstruct(controller) && isfield(controller,'qp_nWSR') && ...
        isfinite(double(controller.qp_nWSR)) && double(controller.qp_nWSR)>0
    limit = double(controller.qp_nWSR);
end
end

function [trace,qp_status,qp_records,log_meta] = parse_sqp_solver_log(path)
trace = empty_sqp_trace();
qp_status = strings(0,1);
qp_records = empty_qp_records();
log_meta = empty_log_meta();
if ~isfile(path)
    return
end
lines = splitlines(string(fileread(path)));
iteration = zeros(0,1);
objective = zeros(0,1);
inf_pr = zeros(0,1);
inf_du = zeros(0,1);
alpha_pr = zeros(0,1);
numeric_rows = cell(0,1);
numeric_row_text = strings(0,1);
table_header = "";
first_data_row = "";
number_pattern = '[+-]?(?:(?:\d+\.?\d*)|(?:\.\d+))(?:[eEdD][+-]?\d+)?';
for k = 1:numel(lines)
    line = char(lines(k));
    if isempty(table_header) && ~isempty(regexp(line, ...
            '(^|\s)Iter\s+Sing\s+fk\s+\|pr\|', 'once'))
        table_header = string(line);
    end
    % Preserve every numeric column of every printed table row.  These are
    % deliberately kept uninterpreted: the qpOASES/qrqp table is not an
    % SQP alpha_pr trace.
    if ~isempty(regexp(line,'^\s*[0-9]+\s+', 'once'))
        number_tokens = regexp(line,number_pattern,'match');
        if numel(number_tokens)>=2
            row = nan(1,numel(number_tokens));
            for nt = 1:numel(number_tokens)
                token_numeric = strrep(number_tokens{nt},'D','E');
                token_numeric = strrep(token_numeric,'d','e');
                row(nt) = str2double(token_numeric);
            end
            numeric_rows{end+1,1} = row; %#ok<AGROW>
            numeric_row_text(end+1,1) = string(line); %#ok<AGROW>
            if strlength(first_data_row)==0 && strlength(table_header)>0
                first_data_row = string(line);
            end
        end
    end
    token = regexp(line, ...
        '^\s*([0-9]+)\s+([+\-0-9.eE]+)\s+([+\-0-9.eE]+)\s+([+\-0-9.eE]+)\s+', ...
        'tokens','once');
    if ~isempty(token)
        iteration(end+1,1) = str2double(token{1}); %#ok<AGROW>
        objective(end+1,1) = str2double(token{2}); %#ok<AGROW>
        inf_pr(end+1,1) = str2double(token{3}); %#ok<AGROW>
        inf_du(end+1,1) = str2double(token{4}); %#ok<AGROW>
        % The alpha column is printed later in the row.  Keeping it NaN is
        % preferable to confusing a qpOASES step length with alpha_pr.
        alpha_pr(end+1,1) = NaN; %#ok<AGROW>
    end
end
% Classify one status per QP block.  qpOASES emits an explicit ``QP NO.''
% header, whereas qrqp emits one ``Iter Sing ...'' table header per QP and
% does not print a QP number.  Use either native form so every QP retains
% its status and consumed active-set/QR iterations instead of a synthetic
% NaN record.
qp_number_headers = find(contains(lines,"QP NO."));
iter_headers = find(~cellfun('isempty',regexp(cellstr(lines), ...
    '^\s*Iter\s+Sing\s+fk\s+\|pr\|','once')));
if ~isempty(qp_number_headers)
    header_index = qp_number_headers;
    header_kind = "qpoases";
else
    % CasADi repeats the table header every printed page.  A real qrqp
    % block is the header whose next numeric row starts at iteration zero;
    % page headers followed by iteration 10, 20, ... are not new QPs.
    header_index = iter_headers(arrayfun(@(q) next_row_is_zero(lines,q),iter_headers));
    header_kind = "qrqp";
end
for h = 1:numel(header_index)
    first_line = header_index(h);
    if h<numel(header_index)
        last_line = header_index(h+1)-1;
    else
        last_line = numel(lines);
    end
    block_lines = lines(first_line:last_line);
    block = strjoin(block_lines,newline);
    failed = ~isempty(regexpi(char(block), ...
        'QP\s+(?:NOT\s+SOLVED|FAILED|ERROR|UNSOLVED)|QP\s+SOLUTION\s+FAILED|ERROR:\s*Maximum number of working set recalculations|Maximum number of working set recalculations performed', ...
        'once'));
    if failed
        qp_status(end+1,1) = "QP FAILED"; %#ok<AGROW>
    else
        qp_status(end+1,1) = "QP SOLVED"; %#ok<AGROW>
    end
    qp_number_token = regexp(char(lines(first_line)), ...
        'QP NO\.\s*([0-9]+)','tokens','once');
    if isempty(qp_number_token) || header_kind=="qrqp"
        qp_number = h;
    else
        qp_number = str2double(qp_number_token{1});
    end
    row_iterations = zeros(0,1);
    for block_line = 1:numel(block_lines)
        row_token = regexp(char(block_lines(block_line)), ...
            '^\s*([0-9]+)\s+[01]\s+','tokens','once');
        if ~isempty(row_token)
            row_iterations(end+1,1) = str2double(row_token{1}); %#ok<AGROW>
        end
    end
    if isempty(row_iterations)
        consumed = NaN;
    else
        consumed = max(row_iterations)+1;
    end
    if failed
        detail = "qpOASES failure marker";
    else
        detail = "QP SOLVED";
    end
    qp_records = [qp_records; table(qp_number,string(h), ...
        qp_status(end),consumed,detail, ...
        'VariableNames',qp_records.Properties.VariableNames)]; %#ok<AGROW>
end
trace = table(iteration,objective,inf_pr,inf_du,alpha_pr);
if ~isempty(numeric_rows)
    width = max(cellfun(@numel,numeric_rows));
    matrix = nan(numel(numeric_rows),width);
    for r = 1:numel(numeric_rows)
        matrix(r,1:numel(numeric_rows{r})) = numeric_rows{r};
    end
else
    matrix = zeros(0,0);
end
log_meta.numeric_columns = matrix;
log_meta.table_header = table_header;
log_meta.first_data_row = first_data_row;
log_meta.numeric_row_text = numeric_row_text;
end

function meta = empty_log_meta()
meta = struct('numeric_columns',zeros(0,0), ...
    'table_header',"",'first_data_row',"", ...
    'numeric_row_text',strings(0,1));
end

function [stats,trace] = attach_iteration_diagnostics(stats,trace,meta)
%ATTACH_ITERATION_DIAGNOSTICS Keep alpha_pr provenance explicit.
if nargin<1 || isempty(stats) || ~isstruct(stats)
    stats = struct;
end
field_names = strings(0,1);
iterations = struct;
if isfield(stats,'iterations') && isstruct(stats.iterations)
    iterations = stats.iterations;
    field_names = string(fieldnames(iterations));
end
stats.checkpoint_stats_iterations_fieldnames = field_names;
stats.checkpoint_log_numeric_columns = double(meta.numeric_columns);
stats.checkpoint_log_table_header = string(meta.table_header);
stats.checkpoint_log_first_data_row = string(meta.first_data_row);
stats.checkpoint_log_numeric_row_text = string(meta.numeric_row_text(:));
stats.checkpoint_alpha_pr_source = "unavailable";
stats.checkpoint_alpha_pr_available = false;

if isstruct(iterations) && isfield(iterations,'alpha_pr')
    alpha = checkpoint_numeric_vector(iterations.alpha_pr);
    if ~isempty(alpha)
        stats.checkpoint_alpha_pr_source = "stats.iterations.alpha_pr";
        stats.checkpoint_alpha_pr_available = true;
        stats.checkpoint_alpha_pr = alpha;
        % Prefer a native iteration trace whenever its fields are present;
        % otherwise only replace alpha when the diary rows align exactly.
        native = native_iteration_trace(iterations,alpha);
        if ~isempty(native)
            trace = native;
        elseif height(trace)==numel(alpha)
            trace.alpha_pr = alpha(:);
        else
            stats.checkpoint_alpha_pr_trace_length_mismatch = ...
                [height(trace),numel(alpha)];
        end
        return
    end
end
stats.checkpoint_alpha_pr = zeros(0,1);
stats.checkpoint_alpha_pr_note = ...
    "alpha_pr absent from stats.iterations; raw log columns/header retained without column identification";
end

function trace = native_iteration_trace(iterations,alpha)
% Return a diagnostic trace only when the native series have compatible size.
n = numel(alpha);
objective = native_iteration_field(iterations,{'objective','obj','f'},n);
inf_pr = native_iteration_field(iterations,{'inf_pr'},n);
inf_du = native_iteration_field(iterations,{'inf_du'},n);
if isempty(objective) || isempty(inf_pr) || isempty(inf_du)
    trace = table;
    return
end
iteration = (0:n-1)';
trace = table(iteration,objective(:),inf_pr(:),inf_du(:),alpha(:), ...
    'VariableNames',{'iteration','objective','inf_pr','inf_du','alpha_pr'});
end

function value = native_iteration_field(iterations,names,n)
value = [];
for k = 1:numel(names)
    if isfield(iterations,names{k})
        candidate = checkpoint_numeric_vector(iterations.(names{k}));
        if numel(candidate)==n
            value = candidate;
            return
        end
    end
end
end

function value = checkpoint_numeric_vector(raw)
value = zeros(0,1);
try
    value = double(full(raw(:)));
catch
    try
        value = double(raw(:));
    catch
        value = zeros(0,1);
    end
end
value = value(:);
end

function tf = next_row_is_zero(lines,header)
tf=false;
for q=header+1:min(numel(lines),header+4)
    tok=regexp(char(lines(q)),'^\s*([0-9]+)\s+[01]\s+','tokens','once');
    if ~isempty(tok), tf=(str2double(tok{1})==0); return; end
end
end

function trace = empty_sqp_trace()
trace = table(zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1),zeros(0,1), ...
    'VariableNames',{'iteration','objective','inf_pr','inf_du','alpha_pr'});
end

function records = empty_qp_records()
records = table(zeros(0,1),strings(0,1),strings(0,1), ...
    zeros(0,1),strings(0,1), ...
    'VariableNames',{'native_qp','local_qp','status', ...
    'nwsr_consumed','detail'});
end

function save_logging_diagnostic(log_path,step_index,logging_exception_text, ...
        qp_ledger_mismatch)
%SAVE_LOGGING_DIAGNOSTIC Persist only non-empty parser diagnostics.
if strlength(string(logging_exception_text))==0 && ...
        ~(numel(qp_ledger_mismatch)==2 && all(isfinite(qp_ledger_mismatch)) && ...
        qp_ledger_mismatch(1)~=qp_ledger_mismatch(2))
    return
end
try
    if strlength(string(log_path))==0
        return
    end
    record = struct;
    record.step_index = double(step_index);
    record.logging_exception_text = string(logging_exception_text);
    record.qp_ledger_mismatch = double(qp_ledger_mismatch(:).');
    path = [char(log_path) '.diag.mat'];
    save(path,'record','-v7');
catch
    % A diagnostic write must never affect the solver result.
end
end

function reset_nlp_callback(controller)
if ~isfield(controller,'nlp_callback') || isempty(controller.nlp_callback)
    return
end
cb = controller.nlp_callback;
cb.data_x = zeros(size(cb.data_x,1),0);
cb.data_f = zeros(1,0);
cb.data_g = zeros(size(cb.data_g,1),0);
cb.data_lam_x = zeros(size(cb.data_lam_x,1),0);
cb.data_lam_g = zeros(size(cb.data_lam_g,1),0);
end

function save_nlp_callback_trace(controller,step_index,solver_kind,solver_arguments, ...
    stats,trace,qp_status,qp_records,log_path,exception_text)
%SAVE_NLP_CALLBACK_TRACE Persist the requested scalar and iterate record.
% The solve path never reads it back.
if ~isfield(controller,'nlp_callback') || isempty(controller.nlp_callback)
    return
end
if ~isfield(controller,'nlp_callback_directory') || ...
        isempty(controller.nlp_callback_directory)
    return
end
directory = char(controller.nlp_callback_directory);
if ~isfolder(directory), mkdir(directory); end
cb = controller.nlp_callback;
parameter = solver_argument_value(solver_arguments,'p');
if isempty(parameter), parameter = zeros(controller.parameter_count,1); end
last_raw = zeros(0,1);
if ~isempty(cb.data_x) && isfield(controller,'raw_constraint_function')
    try
        last_raw = full(controller.raw_constraint_function( ...
            cb.data_x(:,end),parameter));
    catch
        last_raw = zeros(0,1);
    end
end
record = struct;
record.step_index = double(step_index);
record.solver_kind = string(solver_kind);
record.callback_x = double(cb.data_x);
record.callback_f = double(cb.data_f);
record.callback_g = double(cb.data_g);
record.callback_lam_x = double(cb.data_lam_x);
record.callback_lam_g = double(cb.data_lam_g);
record.parameter = double(parameter(:));
record.lbx = double(controller.lbx(:));
record.ubx = double(controller.ubx(:));
record.lbg = double(controller.lbg(:));
record.ubg = double(controller.ubg(:));
record.nX = double(controller.nX);
record.nZ = double(controller.nZ);
record.nU = double(controller.nU);
record.Np = double(controller.Np);
record.nx = double(controller.nx);
record.nu = double(controller.nu);
record.raw_constraint_last = double(last_raw(:));
record.trace = trace;
record.qp_status = string(qp_status(:));
record.qp_records = qp_records;
record.log_path = string(log_path);
record.exception_text = string(exception_text);
if isfield(stats,'logging_exception_text')
    record.logging_exception_text = string(stats.logging_exception_text);
else
    record.logging_exception_text = "";
end
if isfield(stats,'qp_ledger_mismatch')
    record.qp_ledger_mismatch = double(stats.qp_ledger_mismatch(:).');
else
    record.qp_ledger_mismatch = [NaN,NaN];
end
if isfield(stats,'return_status')
    record.return_status = string(stats.return_status);
else
    record.return_status = "";
end
if isfinite(double(step_index))
    step_text = sprintf('%04d',round(double(step_index)));
else
    step_text = 'nan';
end
if isfield(controller,'nlp_callback_prefix') && ...
        ~isempty(controller.nlp_callback_prefix)
    prefix = char(controller.nlp_callback_prefix);
else
    prefix = 'nlp_callback_trace';
end
path = fullfile(directory,sprintf('%s_step%s.mat',prefix,step_text));
if isfile(path)
    suffix = 2;
    while isfile(strrep(path,'.mat',sprintf('_%d.mat',suffix))), suffix=suffix+1; end
    path = strrep(path,'.mat',sprintf('_%d.mat',suffix));
end
save(path,'record','-v7');
end

function value = solver_argument_value(arguments,name)
value = [];
for k=1:2:(numel(arguments)-1)
    key = arguments{k};
    if (ischar(key) || isstring(key)) && string(key)==string(name)
        value = full(arguments{k+1});
        return
    end
end
end
