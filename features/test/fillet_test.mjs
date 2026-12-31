// node fillet_test.mjs <manifold.js>: the JS binding.
import assert from 'node:assert';
import {pathToFileURL} from 'node:url';

const {default: Module} = await import(pathToFileURL(process.argv[2]));
const wasm = await Module();
wasm.setup();
const {Manifold, fillet} = wasm;
const near = (a, b, within) =>
    assert(Math.abs(a - b) < within, `${a} is not ${b}`);

const cube = Manifold.cube([40, 30, 20]);
const options = {
  isChosen: ({start, end}) =>
      start[1] === 0 && end[1] === 0 && start[2] === 20 && end[2] === 20,
  quality: 128
};
// What a ball with radius 1 leaves of the corner, in 32 strips.
const corner = 1 - 16 * Math.sin(Math.PI / 64);
near(fillet(cube, 3, options).volume(), 24000 - 40 * corner * 9, 0.01);
const radiusAt = ([x]) => 2 + x * 6 / 40;
near(
    fillet(cube, 0, {...options, radiusAt}).volume(),
    24000 - 40 * corner * (8 * 8 + 8 * 2 + 2 * 2) / 3, 0.01);

// 5 along the top and 2 down the front.
const distancesAt = ({normal}) => normal[0][2] > 0.5 ? [5, 2] : [2, 5];
const chamfer = fillet(cube, 0, {...options, distancesAt});
near(chamfer.volume(), 24000 - 40 * 5, 0.01);
near(chamfer.trimByPlane([0, 0, 1], 19).boundingBox().min[1], 2.5, 0.01);

// All edges, and a corner that the ball turns round.
assert(fillet(cube, 3).volume() < 24000);
const block = cube.add(Manifold.cube([10, 10, 40]).translate([10, 10, 0]));
const isInside = ({start, end}) =>
    start[2] === 20 && end[2] === 20 && start[0] % 40 > 0 && end[0] % 40 > 0;
near(
    fillet(block, 2, {isChosen: isInside, quality: 128}).volume() -
        block.volume(),
    40 * 4 * (1 - Math.PI / 4) + 2.4, 0.2);

const failure = new Error('from the callback');
const fail = () => {
  throw failure;
};
for (const name of ['isChosen', 'radiusAt', 'distancesAt'])
  assert.throws(() => fillet(cube, 1, {[name]: fail}), failure);
assert.throws(
    () => fillet(cube, 1, {radiusAt: () => NaN}),
    {code: 'InvalidConstruction'});
assert.throws(() => fillet(cube, 0), {code: 'InvalidConstruction'});
assert(fillet(cube, 100).isEmpty());
console.log('all passed');
