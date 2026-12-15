function s = thesis_style(on)
%THESIS_STYLE Turn the LaTeX thesis plotting style on or off, and return its settings
%
%   s = thesis_style()       turn the thesis style on (affects every new figure)
%   s = thesis_style(true)   same
%   thesis_style(false)      back to MATLAB's normal defaults
%
%   Returned settings, e.g.:
%     fig = s.figure();                     % full text width, default height
%     fig = s.figure(6);                    % full width, 6 cm high
%     fig = s.figure(6, s.half_width_cm);   % half width, 6 cm high
%     plot(x, y, 'Color', s.colors(1, :), 'LineWidth', s.line_width);
%     s.save(fig, fullfile(fig_dir, 'my_figure'));     % writes my_figure.pdf
%
%   Change the values below once, and every script that calls thesis_style follows.
%   Written with assistance from Claude (Anthropic), 2026.


if nargin < 1, on = true; end

% ---- Thesis settings (edit here) ---------------------------------------
s.width_cm      = 16;      % full text width
s.half_width_cm = 7.8;     % for two figures side by side
s.font_size     = 9;
s.line_width    = 1.2;
s.colors        = lines(7);                    % default colour order, change if you like
s.resolution    = 300;                         % dpi for image content in the PDF
% ------------------------------------------------------------------------

names = {'defaultAxesFontSize', 'defaultTextFontSize', 'defaultLegendFontSize', ...
         'defaultTextInterpreter', 'defaultAxesTickLabelInterpreter', ...
         'defaultLegendInterpreter', 'defaultColorbarTickLabelInterpreter', ...
         'defaultLineLineWidth', 'defaultAxesBox', 'defaultAxesTickDir'};

if on
    values = {s.font_size, s.font_size, s.font_size, ...
              'latex', 'latex', 'latex', 'latex', ...
              s.line_width, 'on', 'out'};
    for i = 1:numel(names)
        set(groot, names{i}, values{i});
    end
else
    for i = 1:numel(names)
        set(groot, names{i}, 'remove');            % back to MATLAB's factory value
    end
end

% Figure helper: s.figure(height_cm) or s.figure(height_cm, width_cm)
s.height_cm = 8;           % default height
s.figure = @(varargin) new_figure(s, varargin{:});

% Save helper: vector PDF for line plots, image content for images (imagesc)
% s.save = @(fig, base, varargin) save_pdf(fig, base, s.resolution, varargin{:});
s.save = @(fig, base, varargin) save_png(fig, base, s.resolution, varargin{:});

end

function fig = new_figure(s, height_cm, width_cm)
% New white figure with the thesis width (or a given width) and height in cm
if nargin < 2 || isempty(height_cm), height_cm = s.height_cm; end
if nargin < 3 || isempty(width_cm),  width_cm  = s.width_cm;  end
fig = figure('Units', 'centimeters', 'Position', [2 2 width_cm height_cm], 'Color', 'w');
end

function save_pdf(fig, base, resolution, content)
% content: 'vector' (default, line plots) or 'image' (imagesc, large data)
if nargin < 4, content = 'vector'; end
exportgraphics(fig, [char(base) '.pdf'], 'ContentType', content, 'Resolution', resolution);
fprintf('Saved %s.pdf\n', base);
end

function save_png(fig, base, resolution, content)
% content: 'vector' (default, line plots) or 'image' (imagesc, large data)
if nargin < 4, content = 'vector'; end
exportgraphics(fig, [char(base) '.png'], 'ContentType', content, 'Resolution', resolution);
fprintf('Saved %s.png\n', base);
end