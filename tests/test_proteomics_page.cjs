// Exercise the page's actual script with generated data and a minimal DOM.
const fs = require('node:fs');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const path = require('node:path');
const root = path.join(__dirname, '..');
const html = fs.readFileSync(path.join(root, 'docs/proteomics.html'), 'utf8');
const data = JSON.parse(fs.readFileSync(path.join(root, 'docs/proteomics.json'), 'utf8'));
const nodes = Object.fromEntries([...html.matchAll(/id="([^"]+)"/g)]
  .map(m => [m[1], {value: '', innerHTML: '', textContent: ''}]));
nodes.metric.value = 'pv'; // The selected option in the HTML.
assert.match(html, /<option value="pv" selected>/);
const context = vm.createContext({
  document: {getElementById: id => nodes[id]},
  fetch: async () => ({ok: true, json: async () => data}),
});
vm.runInContext(html.match(/<script>([\s\S]*?)<\/script>/)[1], context);
setImmediate(() => {
  assert.match(nodes.status.textContent, /40 samples/);
  assert.equal(nodes.metric.disabled, false);
  const counts = () => [...nodes.counts.innerHTML.matchAll(/<tr><td>([^<]+)<\/td><td>(\d+)<\/td><td>(\d+)<\/td><td>(\d+)<\/td><\/tr>/g)]
    .map(m => +m[3] + +m[4]);
  assert.deepEqual(counts(), [0, 0, 0, 0, 9]);
  const fdr = Object.fromEntries(['volcano', 'course', 'rna', 'counts', 'top']
    .map(id => [id, nodes[id].innerHTML]));
  assert.equal(nodes.rawnote.hidden, true);

  nodes.metric.value = 'raw_pv';
  nodes.metric.onchange();
  assert.deepEqual(counts(), [410, 451, 254, 294, 401]);
  assert.equal(nodes.rawnote.hidden, false);
  for (const id of ['volcano', 'course', 'rna', 'top']) {
    assert.match(nodes[id].innerHTML, /Raw p-value/);
    assert.notEqual(nodes[id].innerHTML, fdr[id]);
  }
  for (const id of ['countsnote', 'volcanonote', 'coursenote']) {
    assert.match(nodes[id].textContent, /Raw p-value/);
  }
  // COX1 remains untested at 72 h in both modes; null must not become p=0.
  const cox1 = data.genes.indexOf('MT-CO1');
  assert.equal(data.raw_pv[4][cox1], null);
  assert.equal(vm.runInContext(`sig(4, ${cox1})`, context), false);
  nodes.metric.value = 'pv';
  nodes.metric.onchange();
  for (const [id, value] of Object.entries(fdr)) assert.equal(nodes[id].innerHTML, value);
  assert.equal(nodes.rawnote.hidden, true);
  nodes.time.value = '4';
  nodes.time.onchange();
  assert.equal((nodes.top.innerHTML.match(/<tr>/g) || []).length, 10);
  console.log('Passed: FDR default, raw counts, plot/table labels, marker updates, missing values, switch back, time selector.');
});
