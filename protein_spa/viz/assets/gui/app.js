/* protein-spa GUI. Same page in a browser (HTTP transport) and inside an MCP App
 * host (postMessage JSON-RPC to the host, which calls the server's viewer_rpc tool). */
'use strict';
(async () => {
    const $ = id => document.getElementById(id);
    const el = (tag, attrs = {}, ...children) => {
        const node = document.createElement(tag);
        for (const [k, v] of Object.entries(attrs)) {
            if (k === 'class') node.className = v;
            else if (k.startsWith('on')) node.addEventListener(k.slice(2), v);
            else node.setAttribute(k, v);
        }
        for (const c of children) if (c != null) node.append(c instanceof Node ? c : document.createTextNode(String(c)));
        return node;
    };
    const svg = (tag, attrs = {}) => {
        const node = document.createElementNS('http://www.w3.org/2000/svg', tag);
        for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
        return node;
    };
    const status = (text, isError = false) => { $('status').textContent = text; $('status').className = isError ? 'error' : ''; };

    // ------------------------------------------------------------------ transports
    function httpTransport() {
        const call = async (op, args = {}) => {
            const r = await fetch(`api/${op}`, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(args) });
            const body = await r.json().catch(() => ({ success: false, message: `HTTP ${r.status}` }));
            if (!r.ok || body.success === false) throw new Error(body.message || `HTTP ${r.status}`);
            return body;
        };
        return {
            kind: 'http', call,
            frame: async (sid, index) => {
                const r = await fetch(`api/frame?sid=${encodeURIComponent(sid)}&index=${index}`, { cache: 'no-store' });
                if (!r.ok) throw new Error(`Frame ${index + 1}: HTTP ${r.status}`);
                return new Float32Array(await r.arrayBuffer());
            },
            fileUrl: async (sid, path) => `files?sid=${encodeURIComponent(sid)}&path=${encodeURIComponent(path)}`,
            upload: async file => {
                const r = await fetch('upload', { method: 'POST', body: file,
                    headers: { 'Content-Type': 'application/octet-stream', 'X-Spa-Filename': encodeURIComponent(file.name) } });
                const body = await r.json().catch(() => ({ success: false, message: `HTTP ${r.status}` }));
                if (!r.ok || body.success === false) throw new Error(body.message || `HTTP ${r.status}`);
                return body;
            },
            ready: async () => (await call('config')),
        };
    }
    function mcpAppTransport() {
        let nextId = 0, resolveOpened;
        const waiting = new Map();
        const opened = new Promise(resolve => { resolveOpened = resolve; });
        const send = message => window.parent.postMessage({ jsonrpc: '2.0', ...message }, '*');
        window.addEventListener('message', event => {
            const m = event.data;
            if (event.source !== window.parent || !m || m.jsonrpc !== '2.0') return;
            if (m.method === 'ui/notifications/tool-result') { resolveOpened(m.params); return; }
            if (m.method && m.id !== undefined) { send({ id: m.id, result: {} }); return; }   // ping, ui/resource-teardown
            const pending = waiting.get(m.id);
            if (!pending) return;
            waiting.delete(m.id); clearTimeout(pending.timer);
            m.error ? pending.reject(new Error(m.error.message)) : pending.resolve(m.result);
        });
        const rpc = (method, params) => new Promise((resolve, reject) => {
            const id = ++nextId;
            const timer = setTimeout(() => { waiting.delete(id); reject(new Error(`${method} timed out`)); }, 180000);
            waiting.set(id, { resolve, reject, timer });
            send({ id, method, params });
        });
        const unwrap = result => {
            if (result?.structuredContent) return result.structuredContent;
            try { return JSON.parse(result?.content?.[0]?.text); } catch { return null; }
        };
        const call = async (op, args = {}) => {
            const result = await rpc('tools/call', { name: 'viewer_rpc', arguments: { op, args } });
            const payload = unwrap(result);
            if (!payload) throw new Error(result?.content?.[0]?.text || 'Empty reply from the server');
            if (result.isError || payload.success === false) throw new Error(payload.message || 'Request failed');
            return payload;
        };
        const b64 = text => Uint8Array.from(atob(text), c => c.charCodeAt(0));
        return {
            kind: 'mcp-app', call,
            frame: async (sid, index) => {
                const bytes = b64((await call('frame', { sid, index })).data);
                return new Float32Array(bytes.buffer, bytes.byteOffset, bytes.byteLength / 4);
            },
            fileUrl: async (sid, path) => { const p = await call('file', { sid, path }); return `data:${p.mime};base64,${p.data}`; },
            ready: async () => {
                await rpc('ui/initialize', { appInfo: { name: 'protein-spa-viewer', version: '0.1.0' },
                    appCapabilities: {}, protocolVersion: '2026-01-26' });
                send({ method: 'ui/notifications/initialized', params: {} });
                send({ method: 'ui/notifications/size-changed', params: { height: document.documentElement.scrollHeight } });
                const config = await call('config');
                const result = await opened;
                const shown = unwrap(result);
                if (result?.isError || !shown?.session) throw new Error(result?.content?.[0]?.text || 'Could not open the structure');
                return { ...config, opened: await call('session', { sid: shown.session }) };
            },
        };
    }
    function staticTransport() {
        const data = JSON.parse(document.getElementById('spa-data').textContent);
        const gunzip = async b64 => {
            const bytes = Uint8Array.from(atob(b64), c => c.charCodeAt(0));
            const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'));
            return new Response(stream).arrayBuffer();
        };
        let frames = null;
        return {
            kind: 'static',
            call: async op => {
                if (op === 'structure') return { pdb: new TextDecoder().decode(await gunzip(data.pdb_gz)) };
                throw new Error('Not available in an exported page');
            },
            frame: async (sid, index) => {
                frames = frames || new Float32Array(await gunzip(data.frames_gz));
                const size = 3 * data.info.atom_count;
                return frames.subarray(index * size, (index + 1) * size);
            },
            fileUrl: async () => { throw new Error('Not available in an exported page'); },
            ready: async () => ({ review_checks: {}, opened: { session: 'static', info: data.info, triage: data.triage } }),
        };
    }
    const transport = { 'mcp-app': mcpAppTransport, static: staticTransport }[window.SPA_MODE]?.() || httpTransport();
    if (transport.kind !== 'http') document.body.classList.add(`mode-${transport.kind}`);
    if (transport.kind === 'static') {
        for (const b of document.querySelectorAll('#tabs button[data-server]')) b.hidden = true;
    }

    // ------------------------------------------------------------------ state
    const S = { v: null, session: null, info: null, triage: null, selected: null, frame: 0,
                playing: false, epoch: 0, cache: new Map(), previews: [], config: null };

    // ------------------------------------------------------------------ tabs
    for (const button of document.querySelectorAll('#tabs button')) {
        button.addEventListener('click', () => {
            for (const b of document.querySelectorAll('#tabs button')) b.setAttribute('aria-selected', String(b === button));
            for (const p of document.querySelectorAll('.panel')) p.hidden = p.id !== `tab-${button.dataset.tab}`;
        });
    }
    const showTab = name => document.querySelector(`#tabs button[data-tab="${name}"]`).click();

    for (const [key, mode] of Object.entries(SpaViewer.COLOR_MODES)) $('color-mode').append(el('option', { value: key }, mode.label));

    // ------------------------------------------------------------------ browsing
    async function browse(path) {
        try {
            const r = await transport.call('browse', { path });
            $('browse-path').textContent = r.path;
            const list = $('browser');
            list.replaceChildren();
            if (r.parent) list.append(el('li', { class: 'dir', onclick: () => browse(r.parent) }, '..'));
            for (const e of r.entries) {
                const li = el('li', { class: e.kind }, e.name);
                li.addEventListener('click', () => {
                    if (e.kind === 'dir') browse(e.path);
                    else if (e.kind === 'traj') $('trajectory-path').value = e.path;
                    else { $('structure-path').value = e.path; $('trajectory-path').value = ''; }
                });
                li.addEventListener('dblclick', () => { if (e.kind === 'structure') openStructure(); });
                list.append(li);
            }
        } catch (error) { status(`Browse failed: ${error.message}`, true); }
    }

    // ------------------------------------------------------------------ open
    async function openStructure(opened) {
        pause();
        try {
            let r = opened;
            if (!r) {
                const structure_file = $('structure-path').value.trim();
                if (!structure_file) throw new Error('Choose a structure file first');
                const solvent = $('opt-solvent').value;
                status('Opening…');
                r = await transport.call('open', {
                    structure_file, trajectory_file: $('trajectory-path').value.trim() || null,
                    hide_solvent: solvent === 'auto' ? null : solvent === 'hide',
                    wrap: $('opt-wrap').checked, superpose: $('opt-superpose').checked,
                    max_frames: Number($('opt-max-frames').value) || 0 });
            }
            S.session = r.session; S.info = r.info; S.triage = r.triage; S.cache.clear(); S.frame = 0; S.selected = null;
            $('structure-path').value = r.info.structure_file; $('trajectory-path').value = r.info.trajectory_file || '';
            if (!r.triage) r.triage = { success: false, message: 'Triage was not included.' };
            $('files').textContent = [r.info.structure_name, r.info.trajectory_name].filter(Boolean).join(' + ');
            status('Loading structure into Mol*…');
            const { pdb } = await transport.call('structure', { sid: S.session });
            const first = r.info.frame_count > 1 ? await getFrame(0) : null;
            await SpaViewer.load(S.v, pdb, r.info, first);
            $('color-mode').value = S.v.mode;
            setupPlayback();
            renderTriage(); renderConfidence(); resetAnalysis();
            if (transport.kind !== 'static') refreshReviews();
            const warn = r.info.warnings.length ? ` · ${r.info.warnings.join(' · ')}` : '';
            status(`${r.info.atom_count.toLocaleString()} atoms shown · ${r.info.frame_count} frame(s)${warn}`);
            showTab('triage');
        } catch (error) { status(`Open failed: ${error.message}`, true); }
    }
    $('open-button').addEventListener('click', () => openStructure());
    $('fetch-button').addEventListener('click', async () => {
        try {
            status('Downloading from RCSB…');
            const r = await transport.call('fetch', { pdb_id: $('pdb-id').value.trim() });
            $('structure-path').value = r.path; $('trajectory-path').value = '';
            await openStructure();
        } catch (error) { status(`Fetch failed: ${error.message}`, true); }
    });

    // ------------------------------------------------------------------ files from this computer
    async function takeFiles(files) {
        const list = Array.from(files || []).filter(f => /\.(pdb|ent|dcd)$/i.test(f.name)).slice(0, 2);
        if (!transport.upload || !list.length) return;
        pause();
        try {
            let structure = null, trajectory = null;
            for (const file of list) {
                status(`Uploading ${file.name}…`);
                const r = await transport.upload(file);
                if (r.kind === 'structure') structure = r.path; else trajectory = r.path;
            }
            if (structure) { $('structure-path').value = structure; if (!trajectory) $('trajectory-path').value = ''; }
            if (trajectory) $('trajectory-path').value = trajectory;
            if (!$('structure-path').value) throw new Error('Add a PDB file too: a DCD on its own has no atoms');
            await openStructure();
        } catch (error) { status(`Upload failed: ${error.message}`, true); }
    }
    if (transport.upload) {
        $('upload-row').hidden = false;
        $('upload-file').addEventListener('change', e => { takeFiles(e.target.files); e.target.value = ''; });
        document.addEventListener('dragover', e => { e.preventDefault(); });
        document.addEventListener('drop', e => { e.preventDefault(); takeFiles(e.dataTransfer?.files); });
    }

    // ------------------------------------------------------------------ playback
    async function getFrame(index) {
        if (!S.cache.has(index)) {
            const p = transport.frame(S.session, index);
            S.cache.set(index, p);
            p.catch(() => S.cache.delete(index));
            if (S.cache.size > 64) S.cache.delete(S.cache.keys().next().value);
        }
        return S.cache.get(index);
    }
    function setupPlayback() {
        const n = S.info.frame_count;
        $('playback').hidden = n <= 1;
        $('frame').max = String(n); $('frame').value = '1';
        showFrameLabel();
    }
    function showFrameLabel() {
        $('frame').value = String(S.frame + 1);
        const source = S.info.frame_sources ? S.info.frame_sources[S.frame] : S.frame * S.info.stride;
        $('frame-label').textContent = `${S.frame + 1} / ${S.info.frame_count} · source frame ${source}`;
    }
    async function seek(index) {
        const n = S.info.frame_count;
        index = ((index % n) + n) % n;
        const floats = await getFrame(index);
        getFrame((index + 1) % n);   // prefetch
        await SpaViewer.setFrame(S.v, index, floats);
        S.frame = index; showFrameLabel();
    }
    function pause() { S.playing = false; S.epoch++; $('play').textContent = 'Play'; }
    async function tick(run) {
        if (!S.playing || run !== S.epoch) return;
        const started = performance.now();
        try { await seek(S.frame + 1); } catch (error) { pause(); status(error.message, true); return; }
        const wait = 1000 / Number($('fps').value) - (performance.now() - started);
        setTimeout(() => tick(run), Math.max(0, wait));
    }
    $('play').addEventListener('click', () => { if (S.playing) pause(); else { S.playing = true; $('play').textContent = 'Pause'; tick(++S.epoch); } });
    $('prev').addEventListener('click', () => { pause(); seek(S.frame - 1).catch(e => status(e.message, true)); });
    $('next').addEventListener('click', () => { pause(); seek(S.frame + 1).catch(e => status(e.message, true)); });
    $('frame').addEventListener('input', e => { pause(); seek(Number(e.target.value) - 1).catch(err => status(err.message, true)); });

    // ------------------------------------------------------------------ viewer toolbar
    $('color-mode').addEventListener('change', e => SpaViewer.setColor(S.v, e.target.value).catch(err => status(err.message, true)));
    $('reset-view').addEventListener('click', () => SpaViewer.resetCamera(S.v));
    $('clear-highlight').addEventListener('click', async () => {
        await SpaViewer.clearHighlight(S.v); S.selected = null; $('selection-label').textContent = '';
        for (const li of document.querySelectorAll('.findings li.selected')) li.classList.remove('selected');
    });

    async function select(shown, focus, label, finding, context) {
        await SpaViewer.highlight(S.v, shown, focus, context);
        S.selected = finding || null;
        $('selection-label').textContent = label || '';
        $('preview-finding').textContent = finding ? `Finding style will render: ${finding.title}` : 'Finding style uses the finding selected in Triage.';
    }
    async function selectResidue(sourceAtom) {
        const r = await transport.call('residue', { sid: S.session, atom: sourceAtom });
        await select(r.shown, r.focus, r.label, null);
    }

    // ------------------------------------------------------------------ triage
    function renderTriage() {
        const t = S.triage;
        const box = $('triage-summary');
        box.replaceChildren();
        if (!t || t.success === false) { box.append(el('p', { class: 'bad' }, t ? t.message : 'No triage')); $('triage-list').replaceChildren(); return; }
        const kv = el('table', { class: 'kv' });
        const row = (k, v) => kv.append(el('tr', {}, el('td', {}, k), el('td', {}, v)));
        row('Title', t.title || '—'); row('Method', t.method || '—');
        row('Resolution', t.resolution ? `${t.resolution} Å` : '—');
        row('Atoms / residues', `${t.atom_count.toLocaleString()} / ${t.residue_count.toLocaleString()} (${t.water_count} waters)`);
        row('Chains', t.chains.map(c => `${c.chain}:${c.first}-${c.last}${c.gaps ? ` (${c.gaps} gaps)` : ''}`).join(', ') || '—');
        row('Het groups', t.het_groups.map(h => `${h.resname}×${h.copies} (${h.kind})`).join(', ') || 'none');
        row('Findings', Object.entries(t.severity_counts).map(([k, v]) => `${v} ${k}`).join(' · ') || 'none');
        box.append(kv);
        if (t.warnings.length) box.append(el('ul', { class: 'warnings' }, ...t.warnings.map(w => el('li', {}, w))));
        const categories = [...new Set(t.findings.map(f => f.category))].sort();
        $('triage-category').replaceChildren(el('option', { value: '' }, 'all categories'), ...categories.map(c => el('option', { value: c }, c)));
        renderFindings();
    }
    function renderFindings() {
        const sev = $('triage-severity').value, cat = $('triage-category').value;
        const list = $('triage-list');
        list.replaceChildren();
        const shown = S.triage.findings.filter(f => (!sev || f.severity === sev) && (!cat || f.category === cat));
        for (const f of shown.slice(0, 400)) {
            const li = el('li', { class: f.severity },
                el('div', { class: 'title' }, el('span', { class: `badge ${f.severity}` }, f.severity), f.title),
                el('div', {}, f.detail),
                el('div', { class: 'meta' }, `${f.checklist ? 'Checklist ' + f.checklist + ' · ' : ''}${f.provenance}${f.shown.length ? '' : ' · not in current view'}`));
            li.addEventListener('click', async () => {
                for (const x of list.querySelectorAll('li.selected')) x.classList.remove('selected');
                li.classList.add('selected');
                await select(f.shown, f.focus, f.title, f, f.context);
            });
            list.append(li);
        }
        if (shown.length > 400) list.append(el('li', { class: 'info' }, `${shown.length - 400} more (filter to see them)`));
    }
    $('triage-severity').addEventListener('change', renderFindings);
    $('triage-category').addEventListener('change', renderFindings);

    // ------------------------------------------------------------------ confidence chart
    const PLDDT_BANDS = [[90, '#0053d6', '> 90 very high'], [70, '#65cbf3', '70–90 confident'], [50, '#ffdb13', '50–70 low'], [0, '#ff7d45', '≤ 50 very low']];
    function renderConfidence() {
        const conf = S.triage?.confidence;
        const chart = $('confidence-chart'), legend = $('confidence-legend'), segs = $('confidence-segments');
        chart.replaceChildren(); legend.replaceChildren(); segs.replaceChildren();
        if (!conf || !conf.per_residue.length) { chart.append(el('p', { class: 'muted' }, 'No polymer residues.')); return; }
        const values = conf.per_residue.map(p => p.value);
        if (Math.max(...values) === Math.min(...values)) {
            chart.append(el('p', { class: 'muted' }, `Every residue has the same value (${values[0]}): this file carries no pLDDT or B-factor information.`));
            return;
        }
        const plddt = conf.kind === 'plddt';
        const max = plddt ? 100 : Math.max(...values, 1), W = 560, H = 180, pad = 26;
        const s = svg('svg', { viewBox: `0 0 ${W} ${H + pad}` });
        const bw = (W - pad) / values.length;
        const color = v => plddt ? PLDDT_BANDS.find(([cut]) => v > cut || cut === 0)[1] : `hsl(${220 - 220 * Math.min(1, v / max)},70%,50%)`;
        conf.per_residue.forEach((p, k) => {
            const h = Math.max(1, (p.value / max) * H);
            const bar = svg('rect', { class: 'bar', x: pad + k * bw, y: H - h, width: Math.max(bw, 0.5), height: h, fill: color(p.value) });
            const tip = svg('title'); tip.textContent = `${p.chain}/${p.resname}${p.resseq}: ${p.value}`; bar.append(tip);
            bar.addEventListener('click', () => select(p.shown, p.focus, `${p.chain}/${p.resname}${p.resseq} · ${p.value}`, null)
                .catch(e => status(e.message, true)));
            s.append(bar);
        });
        for (const tick of plddt ? [50, 70, 90] : [0, Math.round(max / 2), Math.round(max)]) {
            const y = H - (tick / max) * H;
            s.append(svg('line', { x1: pad, x2: W, y1: y, y2: y, stroke: '#ccd', 'stroke-dasharray': '3,3' }));
            const t = svg('text', { x: 0, y: y + 4, 'font-size': 10, fill: '#567' }); t.textContent = String(tick); s.append(t);
        }
        const xl = svg('text', { x: pad, y: H + 18, 'font-size': 11, fill: '#567' });
        xl.textContent = `${conf.per_residue.length} residues · ${plddt ? 'pLDDT' : 'CA B-factor'} · click a bar to select`; s.append(xl);
        chart.append(s);
        if (plddt) {
            legend.append(...PLDDT_BANDS.map(([, c, label]) => el('span', {}, el('i', { style: `background:${c}` }), label)));
            const bins = conf.bins;
            segs.append(el('p', {}, `Residues: ${Object.entries(bins).map(([k, v]) => `${v} ${k.replace(/_/g, ' ')}`).join(' · ')}`));
            if (conf.confident_segments?.length) {
                segs.append(el('h3', {}, 'Confident segments (pLDDT ≥ 70, ≥ 8 residues)'));
                segs.append(el('ul', {}, ...conf.confident_segments.map(g => el('li', {}, `${g.chain}:${g.first}-${g.last} (${g.length} res, mean ${g.mean})`))));
            }
        } else if (conf.stats) {
            segs.append(el('p', { class: 'muted' }, `Mean ${conf.stats.mean}, 95th percentile ${conf.stats.p95}, max ${conf.stats.max}. B-factors are not discussed in Hahn et al. [G].`));
        }
    }

    // ------------------------------------------------------------------ preview
    $('preview-button').addEventListener('click', async () => {
        if (!S.session) return status('Open a structure first', true);
        const style = $('preview-style').value;
        const views = [...document.querySelectorAll('.preview-view:checked')].map(x => x.value);
        if (style === 'finding' && !S.selected) return status('Select a finding in Triage first', true);
        try {
            status('Rendering with PyMOL…');
            const r = await transport.call('preview', { sid: S.session, style, views, finding_id: S.selected?.id || null });
            const box = $('preview-results');
            box.replaceChildren(el('p', { class: 'muted' }, `${style}${r.highlighted_atoms ? ` · ${r.highlighted_atoms} atoms highlighted` : ''}`));
            for (const png of r.pngs) {
                box.append(el('img', { src: await transport.fileUrl(S.session, png), alt: `${style} preview` }), el('div', { class: 'note' }, png));
                S.previews.unshift({ path: png, finding: S.selected?.id || null, style });
            }
            refreshImageChoices();
            status(`Rendered ${r.pngs.length} image(s). Review them in the Review tab.`);
        } catch (error) { status(`Preview failed: ${error.message}`, true); }
    });

    // ------------------------------------------------------------------ review
    function refreshImageChoices() {
        const sel = $('review-image');
        sel.replaceChildren(el('option', { value: '' }, '(no image)'), ...S.previews.map((p, k) =>
            el('option', { value: String(k) }, `${p.style} · ${p.path.split('/').pop()}`)));
        if (S.previews.length) sel.value = '0';
    }
    function buildChecks() {
        const table = $('review-checks');
        table.replaceChildren();
        for (const [name, question] of Object.entries(S.config?.review_checks || {})) {
            const select = el('select', { 'data-check': name }, ...['not_checked', 'pass', 'fail', 'unclear'].map(v => el('option', {}, v)));
            table.append(el('tr', { title: question }, el('td', {}, name.replace(/_/g, ' ')), el('td', {}, select)));
        }
    }
    async function refreshReviews() {
        if (!S.session) return;
        const r = await transport.call('reviews', { sid: S.session }).catch(() => ({ reviews: [] }));
        $('review-list').replaceChildren(...r.reviews.map(x => el('li', {},
            el('span', { class: x.verdict === 'looks_ok' ? 'ok' : 'bad' }, x.verdict), ` · ${x.reviewer} · ${x.created_at.slice(0, 19)} `,
            x.summary ? `— ${x.summary}` : '')));
    }
    $('review-button').addEventListener('click', async () => {
        if (!S.session) return status('Open a structure first', true);
        const pick = S.previews[Number($('review-image').value)];
        const checks = {};
        for (const s of document.querySelectorAll('#review-checks select')) if (s.value !== 'not_checked') checks[s.dataset.check] = s.value;
        try {
            const r = await transport.call('review', { sid: S.session, image_path: pick ? pick.path : null,
                verdict: $('review-verdict').value, reviewer: $('review-reviewer').value, summary: $('review-summary').value,
                checks, findings: $('review-findings').value.split('\n').map(x => x.trim()).filter(Boolean),
                triage_finding_id: pick ? pick.finding : S.selected?.id || null });
            $('review-result').replaceChildren(el('p', { class: r.requires_user_confirmation ? 'bad' : 'ok' },
                `Saved ${r.review_file}${r.requires_user_confirmation ? ' · needs confirmation before continuing' : ''}`));
            refreshReviews();
        } catch (error) { $('review-result').replaceChildren(el('p', { class: 'bad' }, error.message)); }
    });

    // ------------------------------------------------------------------ analysis
    function resetAnalysis() {
        const has = !!S.info?.trajectory_file;
        $('analysis-button').disabled = !has;
        $('analysis-hint').hidden = has;
        $('analysis-results').replaceChildren();
    }
    function lineChart(title, xs, ys, unit, onClick) {
        const W = 560, H = 140, pad = 34;
        const ymin = Math.min(...ys), ymax = Math.max(...ys), span = (ymax - ymin) || 1;
        const s = svg('svg', { viewBox: `0 0 ${W} ${H + 30}` });
        const px = k => pad + (k / Math.max(1, ys.length - 1)) * (W - pad - 6);
        const py = v => 6 + (1 - (v - ymin) / span) * (H - 12);
        if (onClick) {
            const bw = (W - pad - 6) / ys.length;
            ys.forEach((v, k) => {
                const bar = svg('rect', { class: 'bar', x: pad + k * bw, y: py(v), width: Math.max(bw, 0.5), height: H - py(v), fill: '#c0392b' });
                const tip = svg('title'); tip.textContent = `${xs[k]}: ${v.toFixed(2)} ${unit}`; bar.append(tip);
                bar.addEventListener('click', () => onClick(k)); s.append(bar);
            });
        } else {
            s.append(svg('polyline', { points: ys.map((v, k) => `${px(k)},${py(v)}`).join(' '), fill: 'none', stroke: '#1f5fa8', 'stroke-width': 1.5 }));
        }
        for (const v of [ymin, ymax]) { const t = svg('text', { x: 0, y: py(v) + 4, 'font-size': 10, fill: '#567' }); t.textContent = v.toFixed(2); s.append(t); }
        const label = svg('text', { x: pad, y: H + 22, 'font-size': 11, fill: '#567' }); label.textContent = `${title} (${unit})`; s.append(label);
        return el('div', { class: 'chart' }, s);
    }
    $('analysis-button').addEventListener('click', async () => {
        try {
            status('Running RMSD / Rg / RMSF…');
            const r = await transport.call('analysis', { sid: S.session, align_selection: $('analysis-align').value, rmsf_selection: $('analysis-rmsf').value });
            const box = $('analysis-results'), s = r.series;
            box.replaceChildren(
                el('p', {}, `${r.frames} frames · final RMSD ${r.rmsd_A.final} Å (max ${r.rmsd_A.max}) · Rg ${r.rg_A.first} → ${r.rg_A.last} Å · mean RMSF ${r.rmsf_A.mean} Å`),
                lineChart('Backbone RMSD to frame 0', s.frame, s.rmsd, 'Å'),
                lineChart('Radius of gyration', s.frame, s.rg, 'Å'),
                lineChart('RMSF per residue (click to select)', s.rmsf_labels, s.rmsf, 'Å', k => selectResidue(s.rmsf_atoms[k]).catch(e => status(e.message, true))),
                el('p', { class: 'note' }, r.interpretation),
                el('p', { class: 'note' }, `CSV/PNG: ${r.files.plot_png}`));
            status('Analysis done');
        } catch (error) { status(`Analysis failed: ${error.message}`, true); }
    });

    // ------------------------------------------------------------------ export
    $('export-button').addEventListener('click', async () => {
        if (!S.session) return status('Open a structure first', true);
        try {
            status('Writing page…');
            const r = await transport.call('export', { sid: S.session, max_frames: Number($('export-frames').value) || 200,
                max_bytes: Math.round((Number($('export-mb').value) || 8) * 1e6), title: $('export-title').value || null });
            const box = $('export-result');
            box.replaceChildren(el('p', {}, `${r.frames} frame(s), ${(r.page_bytes / 1e6).toFixed(2)} MB → ${r.output_file}`));
            if (transport.kind === 'http') box.append(el('a', { href: await transport.fileUrl(S.session, r.output_file), target: '_blank', rel: 'noopener' }, 'Open the exported page'));
            status('Exported');
        } catch (error) { status(`Export failed: ${error.message}`, true); }
    });

    // ------------------------------------------------------------------ start
    try {
        S.v = await SpaViewer.create('viewer');
        S.config = await transport.ready();
        buildChecks();
        if (S.config.opened) await openStructure(S.config.opened);
        else {
            await browse(S.config.start_dir);
            if (S.config.initial?.structure_file) {
                $('structure-path').value = S.config.initial.structure_file;
                $('trajectory-path').value = S.config.initial.trajectory_file || '';
                await openStructure();
            } else status('Choose a structure in Open (double-click a .pdb to open it).');
        }
    } catch (error) { status(`Unable to start: ${error.message}`, true); }
    window.spaState = S;   // for debugging and tests
})();
