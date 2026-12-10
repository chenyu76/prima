function previous_state = debug_state(varargin)
    % DEBUG_STATE Get or set debug mode, returning the previous mode.
    persistent debugging
    % Persistent variables start as []; test emptiness, not existence.
    if isempty(debugging)
        debugging = false;
    end
    previous_state = debugging;
    if nargin > 0
        debugging = varargin{1};
    end
end
