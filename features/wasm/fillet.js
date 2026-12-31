// Copyright 2026 The Manifold Authors.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//      http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

// Adds fillet() to the module, after bindings.js.
{
  const setup = Module.setup;
  Module.setup = function() {
    setup();

    const vec = ptr => [0, 8, 16].map(k => getValue(ptr + k, 'double'));
    const edge = ptr => ({
      start: vec(ptr),
      end: vec(ptr + 24),
      normal: [vec(ptr + 48), vec(ptr + 72)],
      originalID: [getValue(ptr + 96, 'i32'), getValue(ptr + 100, 'i32')]
    });

    Module.fillet = function(part, radius, options = {}) {
      const {isChosen, radiusAt, distancesAt} = options;
      const {minSharpAngle = 40, isChamfer = false, quality = 0} = options;
      const pointers = [];
      let failure;
      // A pointer to this function, or 0 if there is none.
      const pass = (isThere, signature, call) => {
        if (!isThere) return 0;
        pointers.push(addFunction((...args) => {
          if (failure) return 0;
          try {
            return call(...args);
          } catch (error) {
            // Return normally so C++ can destroy its local allocations.
            failure = {error};
            return 0;
          }
        }, signature));
        return pointers.at(-1);
      };
      let result;
      try {
        result = Module._Fillet(
            part, radius,
            pass(isChosen, 'ii', ptr => isChosen(edge(ptr)) ? 1 : 0),
            pass(radiusAt, 'di', ptr => radiusAt(vec(ptr))),
            pass(distancesAt, 'viii', (out, edgePtr, ptr) => {
              const [first, second] = distancesAt(edge(edgePtr), vec(ptr));
              setValue(out, first, 'double');
              setValue(out + 8, second, 'double');
            }), minSharpAngle, isChamfer, {
              ...Module._DefaultCircularQuality(),
              ...(typeof quality == 'object' ? quality : {segments: quality})
            });
      } finally {
        pointers.forEach(removeFunction);
      }
      const status = result.status();
      if (failure || status !== 'NoError') {
        result.delete();
        throw failure ? failure.error : new Module.ManifoldError(status);
      }
      return result;
    };
  };
}
