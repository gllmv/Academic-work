function h = bode_latex(sys, legends, titleStr)
% bode_latex  Bode plot with LaTeX title/labels and cleaned frequency label.
%
%   bode_latex(sys)
%   bode_latex(sys, legends)
%   bode_latex(sys, legends, titleStr)
%
%   sys      : LTI system or cell array {G1, G2, ...}
%   legends  : cell array of LaTeX legend strings
%   titleStr : LaTeX title string (can include $ ... $)

    % ---- inputs ----
    if ~iscell(sys)
        sys = {sys};
    end
    nSys = numel(sys);

    if nargin < 2 || isempty(legends)
        legends = repmat({''}, 1, nSys);
    end
    if nargin < 3
        titleStr = '';  % no title if empty
    end

    % ---- create bode plot ----
    h = bodeplot(sys);   % pass cell array directly

    % ---- axes from this bodeplot figure ----
   %  ax = findall(h, 'type', 'axes');
   %  for k = 1:numel(ax)
   % %     ax(k).Title.Interpreter    = 'latex';
   %      %ax(k).TickLabelInterpreter = 'latex';
   %  end
   % 
   %  % identify top (magnitude) and bottom (phase) axes
   %  posY = arrayfun(@(a)a.Position(2), ax);
   %  [~, idxBottom] = min(posY);
   %  [~, idxTop]    = max(posY);
   %  axBottom = ax(idxBottom);   % phase axis
   %  axTop    = ax(idxTop);      % magnitude axis
   % 
   %  % ---- set LaTeX labels ----
   % 
   %  % title
   %  if ~isempty(titleStr)
   %      title(axTop, titleStr, 'Interpreter','latex');
   %  end
   % 
   %  % legend
   %  if any(~cellfun(@isempty, legends))
   %      legend(axTop, legends, 'Interpreter','latex', 'Location','best');
   %  end

    
   % ---- bode options ----
    Opts = getoptions(h);
    Opts.FreqUnits = 'Hz';   % changed from 'Hz'
    Opts.MagUnits  = 'dB';      % or 'abs' if preferred
    Opts.FreqScale = 'log';
    Opts.MagScale  = 'log';
    Opts.Grid      = 'on';
    Opts.MagVisible= 'on';
    Opts.PhaseVisible='on';
    Opts.ShowMargins= 'on';
    setoptions(h, Opts);
end