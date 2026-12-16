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
const seasonButtons = ['spring', 'summer', 'autumn', 'winter'].map(name => {
  const button = element();
  button.dataset.solarSeason = name;
  return button;
});
const document = {
  getElementById(id) { if (!elements.has(id)) elements.set(id, element()); return elements.get(id); },
  querySelectorAll(selector) { return selector === '[data-solar-season]' ? seasonButtons : []; },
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
assert.equal(get('building-outline').hidden, false);
assert.equal(get('building-outline').src, 'assets/building_outline.png');
assert.equal(get('building-outline').style.transform, 'translate(-50%, -50%) translate(30px, -20px) scale(1.25)');
for (const [index, season, date] of [[0, 'spring', '2026年3月20日'], [1, 'summer', '2026年6月21日'], [2, 'autumn', '2026年9月23日'], [3, 'winter', '2026年12月22日']]) {
  seasonButtons[index].dispatch('click');
  assert.equal(get('map-image').src, `assets/solar_${season}.png`);
  assert.equal(get('solar-date').textContent, date);
}
get('tab-exposure').dispatch('click');
assert.equal(get('map-image').src, 'assets/exposure_winter.png');
assert.equal(get('controls-exposure').hidden, false);
assert.equal(get('building-outline').src, 'assets/comfort_context.png');
assert.equal(get('legend-unit').textContent, '0–1（単位なし）');
get('tab-wind').dispatch('click');
assert.equal(get('building-outline').hidden, true);
get('zoom-reset').dispatch('click');
assert.equal(get('map-image').style.transform, 'translate(0px, 0px) scale(1)');
viewport.dispatch('wheel', { deltaY: -100 });
assert.equal(get('map-image').style.transform, 'translate(0px, 0px) scale(1.25)');
viewport.dispatch('wheel', { deltaY: 100 });
assert.equal(get('map-image').style.transform, 'translate(0px, 0px) scale(1)');
console.log('Viewer zoom, drag, tab switch, reset, and wheel passed.');
