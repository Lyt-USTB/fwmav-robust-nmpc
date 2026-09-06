function accepted = nmpc_status_accepted(status)
%NMPC_STATUS_ACCEPTED Which solver return statuses count as accepted.
status = string(status);
accepted = status=="Solve_Succeeded" | ...
    status=="Solved_To_Acceptable_Level";
end
