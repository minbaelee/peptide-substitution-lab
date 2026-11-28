'use strict';
const design = $('designer');
const fields = $('design-changes');
const refInput = $('design-reference');
const aminoAcidPattern = /^[ACDEFGHIKLMNPQRSTVWY]+$/i;

function referenceText() {
  return refInput.value.replace(/\s/g, '');
}

function showOriginals() {
  const base = referenceText().toUpperCase();
  for (const row of fields.children) {
    const position = row.querySelector('input').valueAsNumber;
    const old = base[position - 1];
    row.querySelector('output').textContent = old && aminoAcids[old] ? old : '—';
  }
  $('design-error').textContent = '';
  $('add-change').disabled = fields.childElementCount >= 99;
}

function addChange(change) {
  const row = node('div', undefined, 'change-row');
  const positionLabel = node('label', '위치');
  const position = node('input');
  position.type = 'number'; position.min = '1'; position.step = '1';
  position.placeholder = '예: 2';
  if (change) position.value = change.position;
  positionLabel.appendChild(position);
  const original = node('div', '원래 잔기', 'original');
  original.appendChild(node('output', '—'));
  const newLabel = node('label', '바꿀 아미노산');
  const replacement = node('select');
  replacement.appendChild(new Option('선택', ''));
  for (const [aa, name] of Object.entries(aminoAcids)) {
    replacement.appendChild(new Option(aa + ' · ' + name, aa));
  }
  if (change) replacement.value = change.new;
  newLabel.appendChild(replacement);
  const remove = node('button', '삭제', 'remove-change');
  remove.type = 'button';
  remove.setAttribute('aria-label', '이 치환 삭제');
  remove.onclick = () => {row.remove(); showOriginals();};
  row.append(positionLabel, original, newLabel, remove);
  fields.appendChild(row);
  showOriginals();
  return position;
}

function designError(message, field) {
  $('design-error').textContent = message;
  field.focus();
}

$('open-design').onclick = () => {
  const base = currentReference();
  refInput.value = base?.sequence || '';
  fields.replaceChildren();
  const previous = base && $('fasta').value.trim() !== example.trim() ? Object.values(result.changes).filter(sites => sites.length === 1).map(sites => sites[0]) : [];
  if (previous.length) previous.forEach(addChange);
  else addChange();
  design.showModal();
  refInput.focus();
};
$('close-design').onclick = () => design.close();
$('add-change').onclick = () => addChange().focus();
$('design-form').addEventListener('input', showOriginals);
$('design-form').onsubmit = event => {
  event.preventDefault();
  const text = referenceText();
  if (!text) return designError('기준 서열을 입력하세요.', refInput);
  if (!aminoAcidPattern.test(text))
    return designError('기준 서열에는 표준 아미노산 20종의 한 글자 기호만 쓸 수 있습니다.', refInput);
  const base = text.toUpperCase();
  const entries = ['>reference', base];
  const used = new Set();
  for (const row of fields.children) {
    const pos = row.querySelector('input'), select = row.querySelector('select');
    if (!pos.value && !pos.validity.badInput && !select.value) continue;
    const n = pos.valueAsNumber, newAA = select.value;
    if (!Number.isInteger(n) || n < 1 || n > base.length)
      return designError('치환 위치는 1부터 ' + base.length + ' 사이의 정수로 입력하세요.', pos);
    if (!newAA) return designError('이 위치에서 바꿀 아미노산을 선택하세요.', select);
    const old = base[n - 1];
    if (old === newAA) return designError(n + '번의 원래 잔기는 ' + old + '입니다. 다른 잔기를 선택하세요.', select);
    const name = changeName({old: old, position: n, new: newAA});
    if (used.has(name)) return designError(name + ' 치환이 두 번 들어 있습니다.', pos);
    used.add(name);
    entries.push('>variant_' + name, base.slice(0, n - 1) + newAA + base.slice(n));
  }
  const fasta = entries.join('\n') + '\n';
  if (fasta.length > $('fasta').maxLength)
    return designError('한 번에 입력할 수 있는 FASTA는 32,768자입니다. 서열 길이나 치환 개수를 줄여 주세요.', refInput);
  $('fasta').value = fasta;
  design.close();
  edit('내 실험.fasta');
  dispatch('run');
};
