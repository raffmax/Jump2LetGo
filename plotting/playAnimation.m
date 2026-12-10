function playAnimation(fig,update,tEnd,opts)
%PLAYANIMATION Play (and optionally record) an animation in real time.
%   PLAYANIMATION(fig,update,tEnd,opts) calls update(t) for t = 0..tEnd in
%   steps of 1/opts.fps (model time) and shows the frames at opts.slowdown
%   times real time. If opts.saveAs is a file name ending in .gif or .mp4,
%   the frames are also written to that file (at the same playback speed).

fps = opts.fps;
ts  = 0:1/fps:tEnd;                     % model time of the frames

%% Recording: .mp4 through a VideoWriter, anything else as animated GIF
rec   = ~isempty(opts.saveAs);
isMp4 = false;
if rec
    [~,~,ext] = fileparts(opts.saveAs);
    isMp4 = strcmpi(ext,'.mp4');
end
if isMp4
    vw = VideoWriter(opts.saveAs,'MPEG-4');
    vw.FrameRate = fps/opts.slowdown;
    open(vw);
end

%% Frames
t0 = tic;
for k = 1:numel(ts)
    if ~isvalid(fig)                    % figure closed by the user
        return
    end
    update(ts(k));
    drawnow;

    if ~rec
        pause(max(0, ts(k)*opts.slowdown - toc(t0)));   % keep real time
        continue
    end

    fr = getframe(fig);
    if isMp4
        writeVideo(vw,fr);
    else
        [im,map] = rgb2ind(fr.cdata,128);
        if k == 1
            imwrite(im,map,opts.saveAs,'gif','LoopCount',inf,'DelayTime',opts.slowdown/fps);
        else
            imwrite(im,map,opts.saveAs,'gif','WriteMode','append','DelayTime',opts.slowdown/fps);
        end
    end
end

if isMp4
    close(vw);
end
if rec
    fprintf('animation written to %s\n',opts.saveAs);
end
end
