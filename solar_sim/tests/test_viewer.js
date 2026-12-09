const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');

function element() {
  return {
    listeners: {}, style: {}, dataset: {}, clientWidth: 400, clientHeight: 400,
    classList: { toggle() {}, add() {}, remove() {} },
    setAttribute() {}, setPointerCapture() {}, hasPointerCapture() { return false; },
    addEventListener(name, handler) { this.listeners[name] = handler; },
    dispatch(name, props = {}) { this.listeners[name]?.({ preventDefault() {}, ...props }); },
  };
}
const elements = new Map();
const document = {
  getElementById(id) { if (!elements.has(id)) elements.set(id, element()); return elements.get(id); },
  querySelectorAll() { return []; },
};
vm.runInNewContext(fs.readFileSync('viewer/app.js', 'utf8'), { document, window: { addEventListener() {} } });
const get = id => document.getElementById(id);
get('zoom-in').dispatch('click');
const viewport = get('map-viewport');
viewport.dispatch('pointerdown', { button: 0, pointerId: 1, clientX: 0, clientY: 0 });
viewport.dispatch('pointermove', { pointerId: 1, clientX: 30, clientY: -20 });
assert.equal(get('map-image').style.transform, 'translate(30px, -20px) scale(1.25)');
get('tab-solar').dispatch('click');
assert.equal(get('map-image').style.transform, 'translate(30px, -20px) scale(1.25)');
get('zoom-reset').dispatch('click');
assert.equal(get('map-image').style.transform, 'translate(0px, 0px) scale(1)');
viewport.dispatch('wheel', { deltaY: -100 });
assert.equal(get('map-image').style.transform, 'translate(0px, 0px) scale(1.25)');
viewport.dispatch('wheel', { deltaY: 100 });
assert.equal(get('map-image').style.transform, 'translate(0px, 0px) scale(1)');
console.log('Viewer zoom, drag, tab switch, reset, and wheel passed.');
