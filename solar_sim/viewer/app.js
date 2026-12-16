const state = { mode: 'wind', direction: 'West', speed: '20', season: 'winter', solarSeason: 'winter', zoom: 1, x: 0, y: 0 };
const directionLabels = { North: '北風', South: '南風', West: '西風' };
const solarSeasons = window.SOLAR_SEASONS || { spring: ['春', '2026年3月20日'], summer: ['夏', '2026年6月21日'], autumn: ['秋', '2026年9月23日'], winter: ['冬', '2026年12月22日'] };
const $ = (id) => document.getElementById(id);
const image = $('map-image');
const buildingOutline = $('building-outline');
const viewport = $('map-viewport');

function update() {
  const solar = state.mode === 'solar';
  const composite = state.mode === 'exposure';
  for (const mode of ['wind', 'solar', 'exposure']) {
    const active = state.mode === mode;
    $(`tab-${mode}`).classList.toggle('active', active);
    $(`tab-${mode}`).setAttribute('aria-selected', String(active));
    $(`controls-${mode}`).hidden = !active;
  }
  const seasonLabel = state.season === 'winter' ? '冬' : '夏';
  const solarSeason = solarSeasons[state.solarSeason];
  const description = composite ? `${seasonLabel}の代表日 / 西風・基準 20 m/s` : solar ? `${solarSeason[0]}の代表日 / ${solarSeason[1]}` : `${directionLabels[state.direction]} / 基準風速 ${state.speed} m/s`;
  $('solar-date').textContent = solarSeason[1];
  $('map-title').textContent = composite ? '快適さの目安（試作）' : solar ? '日射量分布' : '風速分布';
  $('map-subtitle').textContent = description;
  $('map-tag').textContent = composite ? '試作' : solar ? '日照' : '風';
  $('map-caption').textContent = composite ? `${seasonLabel} · 風と日射による仮の目安` : solar ? `日積算日射量 · ${solarSeason[0]}の代表日` : '風速分布 · 地上 1.5 m';
  $('legend-title').textContent = composite ? '快適さの目安（仮）' : solar ? '日積算日射量' : '風速';
  $('legend-unit').textContent = composite ? '0–1（単位なし）' : solar ? 'kWh/m²/day' : 'm/s';
  $('legend-bar').className = `legend-bar ${composite ? 'exposure-scale' : solar ? 'solar-scale' : 'wind-scale'}`;
  $('legend-ticks').innerHTML = (composite ? ['0', '0.25', '0.5', '0.75', '1'] : solar ? ['0', '1', '2', '3', '4', '5', '6', '7', '8+'] : ['0', '5', '10', '15', '20', '25', '30+']).map(v => `<span>${v}</span>`).join('');
  $('legend-note').textContent = composite ? '赤：仮の目安が低い ／ 青：高い。灰色は建物・風速を推定できない地点。風速は画像からの概算です。' : solar ? '色は晴天を仮定した水平面の日射量、線は建物の概形を示します。' : '色は風速を示します。灰色の領域は建物です。';
  buildingOutline.hidden = !(solar || composite);
  if (solar || composite) buildingOutline.src = composite ? 'assets/comfort_context.png' : 'assets/building_outline.png';
  $('map-error').hidden = true;
  image.alt = `${description}の${composite ? '快適さの仮の目安' : solar ? '日射量' : '風速'}分布図`;
  image.src = composite ? `assets/exposure_${state.season}.png` : solar ? `assets/solar_${state.solarSeason}.png` : `../wind_image/cropped_solar_range/Case_${state.direction}_${state.speed}ms_z1.5_U.png`;
  document.querySelectorAll('[data-direction]').forEach(button => button.classList.toggle('selected', button.dataset.direction === state.direction));
  document.querySelectorAll('[data-speed]').forEach(button => button.classList.toggle('selected', button.dataset.speed === state.speed));
  document.querySelectorAll('[data-exposure-season]').forEach(button => button.classList.toggle('selected', button.dataset.exposureSeason === state.season));
  document.querySelectorAll('[data-solar-season]').forEach(button => button.classList.toggle('selected', button.dataset.solarSeason === state.solarSeason));
}

image.addEventListener('error', () => { $('map-error').hidden = false; });
['wind', 'solar', 'exposure'].forEach(mode => $(`tab-${mode}`).addEventListener('click', () => { state.mode = mode; update(); }));
document.querySelectorAll('[data-direction]').forEach(button => button.addEventListener('click', () => { state.direction = button.dataset.direction; update(); }));
document.querySelectorAll('[data-speed]').forEach(button => button.addEventListener('click', () => { state.speed = button.dataset.speed; update(); }));
document.querySelectorAll('[data-exposure-season]').forEach(button => button.addEventListener('click', () => { state.season = button.dataset.exposureSeason; update(); }));
document.querySelectorAll('[data-solar-season]').forEach(button => button.addEventListener('click', () => { state.solarSeason = button.dataset.solarSeason; update(); }));
function renderMap() {
  const maxX = image.clientWidth * (state.zoom - 1) / 2;
  const maxY = image.clientHeight * (state.zoom - 1) / 2;
  state.x = Math.max(-maxX, Math.min(maxX, state.x));
  state.y = Math.max(-maxY, Math.min(maxY, state.y));
  image.style.transform = `translate(${state.x}px, ${state.y}px) scale(${state.zoom})`;
  buildingOutline.style.width = `${image.clientWidth}px`;
  buildingOutline.style.height = `${image.clientHeight}px`;
  buildingOutline.style.transform = `translate(-50%, -50%) translate(${state.x}px, ${state.y}px) scale(${state.zoom})`;
  viewport.classList.toggle('zoomed', state.zoom > 1);
}
function zoom(delta) {
  state.zoom = Math.max(1, Math.min(3, state.zoom + delta));
  renderMap();
}
$('zoom-in').addEventListener('click', () => zoom(0.25));
$('zoom-out').addEventListener('click', () => zoom(-0.25));
$('zoom-reset').addEventListener('click', () => { state.zoom = 1; state.x = 0; state.y = 0; renderMap(); });
viewport.addEventListener('wheel', event => {
  if (event.deltaY === 0) return;
  event.preventDefault();
  zoom(event.deltaY < 0 ? 0.25 : -0.25);
}, { passive: false });

let drag = null;
viewport.addEventListener('pointerdown', event => {
  if (state.zoom <= 1 || event.button !== 0 || drag) return;
  drag = { id: event.pointerId, x: event.clientX, y: event.clientY, startX: state.x, startY: state.y };
  viewport.setPointerCapture(event.pointerId);
  viewport.classList.add('dragging');
  event.preventDefault();
});
viewport.addEventListener('pointermove', event => {
  if (!drag || event.pointerId !== drag.id) return;
  state.x = drag.startX + event.clientX - drag.x;
  state.y = drag.startY + event.clientY - drag.y;
  renderMap();
});
function endDrag(event) {
  if (!drag || event.pointerId !== drag.id) return;
  drag = null;
  viewport.classList.remove('dragging');
  if (viewport.hasPointerCapture(event.pointerId)) viewport.releasePointerCapture(event.pointerId);
}
viewport.addEventListener('pointerup', endDrag);
viewport.addEventListener('pointercancel', endDrag);
viewport.addEventListener('lostpointercapture', endDrag);
viewport.addEventListener('keydown', event => {
  if (state.zoom <= 1) return;
  const offsets = { ArrowLeft: [25, 0], ArrowRight: [-25, 0], ArrowUp: [0, 25], ArrowDown: [0, -25] };
  if (!offsets[event.key]) return;
  event.preventDefault();
  state.x += offsets[event.key][0];
  state.y += offsets[event.key][1];
  renderMap();
});
window.addEventListener('resize', renderMap);
image.addEventListener('load', renderMap);
update();
