function h = bode_latex(sys, legends, titleStr, GmPm)
% bode_latex  Bode plot with LaTeX title/labels and cleaned frequency label.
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
    idx = numel(legends);

    if nargin < 2 || isempty(legends)
        legends = repmat({''}, 1, nSys);
    end
    if nargin < 3
        titleStr = '';  % no title if empty
    end

    set(groot, 'defaultTextInterpreter',         'latex');
    set(groot, 'defaultAxesTickLabelInterpreter','latex');

    % ---- create bode plot ----
    h = bodeplot(sys{:}); hold on;   % pass cell array directly
    ax = findall(gcf,'Type','axes');
    if GmPm==1
        ax(2).YLim= [-50 150];
    end
    h.XLim= [1e-4 1e4];
    if GmPm == 1
        ax = findall(gcf,'Type','axes');      % returns [phaseAxes; magAxes] order can vary
        magAx = ax(2);    % may need to check order in your release
        phaseAx = ax(1);
        z = sys{1};
        [Gm, Pm, Wcg, Wcp] = margin(z);
        Wcg = Wcg/(2*pi); Wcp = Wcp/(2*pi);
        Gm = 20*log10(Gm);
        gm = plot(magAx,[Wcg,Wcg], [0, -Gm], 'o', 'MarkerSize', 8, 'LineStyle','-', 'LineWidth', 2,'Color','red','DisplayName','Gain Margin');
        gm.Annotation.LegendInformation.IconDisplayStyle = 'off';
        if Wcp>=1
            pm = plot(phaseAx,[Wcp,Wcp], [-180,-180 + Pm], 'x', 'MarkerSize', 8, 'LineStyle','-', 'LineWidth', 2,'Color','red','DisplayName','Phase Margin');        
            pm.Annotation.LegendInformation.IconDisplayStyle = 'off';
        else
            pm = plot(phaseAx,[Wcp,Wcp], [+180,+180 + Pm], 'x', 'MarkerSize', 8, 'LineStyle','-', 'LineWidth', 2,'Color','red','DisplayName','Phase Margin');        
            pm.Annotation.LegendInformation.IconDisplayStyle = 'off';
        end
        l1=xline(Wcp,'--r','LineWidth',0.5,'DisplayName','');
        l1.Annotation.LegendInformation.IconDisplayStyle = 'off';
        l2=xline(magAx,Wcp,'--r','LineWidth',0.5,'DisplayName','');
        l2.Annotation.LegendInformation.IconDisplayStyle = 'off';
        l3=yline(magAx,0,'--r','LineWidth',1,'DisplayName','');
        l3.Annotation.LegendInformation.IconDisplayStyle = 'off';
        l4=yline(-180,'--r','LineWidth',1,'DisplayName','');
        l4.Annotation.LegendInformation.IconDisplayStyle = 'off';
        l5=yline(180,'--r','LineWidth',1,'DisplayName','');
        l5.Annotation.LegendInformation.IconDisplayStyle = 'off';
        l12=xline(Wcg,'--r','LineWidth',0.5,'DisplayName','');
        l12.Annotation.LegendInformation.IconDisplayStyle = 'off';
        l22=xline(magAx,Wcg,'--r','LineWidth',0.5,'DisplayName','');
        l22.Annotation.LegendInformation.IconDisplayStyle = 'off';
    end


    xlabel('');
    title('');
    Opts = getoptions(h);
    Opts.FreqUnits = 'Hz';   % changed from 'Hz'
    Opts.XLim = {[0.0001 10000]}; 
    Opts.MagUnits  = 'dB';      % or 'abs' if preferred
    Opts.FreqScale = 'log';
    Opts.MagScale  = 'log';
    Opts.Grid      = 'on';
    Opts.MagVisible= 'on';
    Opts.PhaseVisible='on';
    Opts.Title.Interpreter  = 'latex';
    Opts.Title.FontSize   = 13.2;
    Opts.XLabel.Interpreter  = 'latex';
    Opts.XLabel.FontSize  = 13.2;
    Opts.YLabel.Interpreter  = 'latex';
    Opts.YLabel.FontSize  = 13.2;
    Opts.TickLabel.FontSize = 10.8;
    Opts.InputLabels.Interpreter  = 'latex';
    Opts.InputLabels.FontSize = 10.8;
    Opts.OutputLabels.Interpreter  = 'latex';
    Opts.OutputLabels.FontSize = 10.8;
    setoptions(h, Opts);
    

    % ---- axes from this bodeplot figure ----
    ax = findall(h, 'type', 'axes');
    for k = 1:numel(ax)
        ax(k).XLabel.Interpreter   = 'latex';
        ax(k).YLabel.Interpreter   = 'latex';
        ax(k).Title.Interpreter    = 'latex';
        ax(k).TickLabelInterpreter = 'latex';
    end

    % identify top (magnitude) and bottom (phase) axes
    posY = arrayfun(@(a)a.Position(2), ax);
    [~, idxBottom] = min(posY);
    [~, idxTop] = max(posY);
    axBottom = ax(idxBottom);   % phase axis
    axTop    = ax(idxTop);      % magnitude axis

    % ---- set LaTeX labels ----
    axBottom.XLabel.String = 'Frequency $\mathrm{(Hz)}$';
    axTop.YLabel.String    = 'Gain $\mathrm{(dB)}$';
    axBottom.YLabel.String = 'Phase $\mathrm{(^\circ)}$';

    % legend, if provided
    if any(~cellfun(@isempty, legends))
        legend( legends, 'Interpreter','latex', 'Location','best');
        lgd = legend;
        if GmPm==1
            lgd.String = lgd.String(1:idx+2);  % remove "B"
        else
            lgd.String = lgd.String(1:idx);  % remove the last legend entry
        end
    end

    % ---- delete MATLAB's extra "Frequency (Hz)" text ----
    txt = findall(h, 'type', 'text');
    for t = txt'
        if ischar(t.String) && strcmp(t.String, 'Frequency (Hz)')
            delete(t);
        elseif isstring(t.String) && t.String == "Frequency (Hz)"
            delete(t);
        end
    end
end