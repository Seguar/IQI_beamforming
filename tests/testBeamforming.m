function tests = testBeamforming
tests = functiontests(localfunctions);
end

function testReferenceChannel(tc)
tone = exp(-2j*pi*17*(0:127)'/128);
offset = [0.1 -0.2 0.4 1.3];
X = tone * exp(1j*offset);
[w, fixed] = cphase(X, 2);
tc.verifyEqual(w, exp(1j*(offset(2)-offset)).', 'AbsTol', 1e-12);
tc.verifyEqual(fixed, repmat(X(:,2),1,4), 'AbsTol', 1e-12);
end

function testAdaptiveFilter(tc)
x = [1+2j; -1j; 2; 0.5+1j];
M = 0.01*eye(2);
[y,w,history] = adaptiveIQCompensation(x, M, zeros(2,1));
tc.verifyEqual(y(1:3), [0; -1j; 2.02], 'AbsTol', 1e-12);
tc.verifyEqual(history(:,end), w);
tc.verifyEqual(adaptiveIQCompensation(zeros(16,1), M, w), zeros(16,1));
end

function testAngleWrap(tc)
angles = -60:10:60;
tone = exp(-2j*pi*17*(0:127)'/128);
X = zeros(128,4,numel(angles));
for k = 1:numel(angles)
    phase = deg2rad([0 180+angles(k) 0 0]);
    X(:,:,k) = tone * exp(1j*(pi*(0:3)*sind(angles(k)) + phase));
end
table = phase_pattern_generator(X, 60, 10, 1, 4, 1, 0.5);
tc.verifyEqual(table(:,2), exp(1j*deg2rad((120:240)')), 'AbsTol', 1e-11);
end

function testExampleSweep(tc)
r = run_beamforming(Plot=false);
tc.verifySize(r.gain, [121 4]);
tc.verifyGreaterThan(min(r.gain,[],'all'), 0);
tc.verifyEqual(r.gain(r.scan == 0,1), 1, 'AbsTol', 1e-12);
tc.verifyEqual(abs(r.steering), ones(121,4), 'AbsTol', 1e-12);
tc.verifyEqual(r.phaseDeg(:,1), zeros(121,1), 'AbsTol', 1e-12);
tc.verifyFalse(isfield(r,'beamformed'));
end

function testThreeSources(tc)
% Synthetic scene with fixed per-channel mismatch and independent receiver noise.
folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
mkdir(folder.Folder, 'phase_cal');
tc.addTeardown(@rng, rng);
rng(17, 'twister');
N = 1025;
n = (0:N-1)';
mismatch = [1 0.8 1.3 0.9] .* exp(1j*deg2rad([0 25 -40 60]));
response = @(angle) exp(1j*pi*sind(angle(:))*(0:3)) .* mismatch;
for a = -60:5:60
    rawData = exp(-2j*pi*123*n/N) * response(a);
    save(fullfile(folder.Folder, 'phase_cal', sprintf('%d.mat',a)), 'rawData');
end
angles = [-30 20 45];
sources = exp(2j*pi*n*[-320 -120 300]/N) .* [3 2 1];
noise = 0.001 * (randn(N,4) + 1j*randn(N,4));
saveFile(20).raw = sources * response(angles) + noise;
save(fullfile(folder.Folder, 'scene.mat'), 'saveFile');
r = run_beamforming(DataDir=folder.Folder, GridStep=5, Capture="scene.mat", ...
    PeakRank=2, Plot=false);
tc.verifyEqual(r.angles, angles);
tc.verifyEqual(r.lookAngle, 20);
tc.verifyEqual(norm(r.weights), 2, 'AbsTol', 1e-12);
tc.verifyEqual(rank(r.R_r), 3);
tc.verifySize(r.beamformed, [N 1]);
levels = abs(sources' * r.beamformed);
tc.verifyGreaterThan(levels(2), 100*max(levels([1 3])));
end
