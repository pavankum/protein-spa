/* protein-spa viewer core: a thin layer over the Mol* Viewer build.
 * Used by the GUI, the exported page and the MCP App. No host-specific APIs.
 * Atom indices are display indices: positions in the PDB text this page loaded. */
'use strict';
(function (global) {
    const PLDDT = [[90, 0x0053d6], [70, 0x65cbf3], [50, 0xffdb13], [-Infinity, 0xff7d45]];
    const NEUTRAL = 0x9aa5ab;
    const COLOR_MODES = {
        chain: { label: 'Chain', theme: 'chain-id' },
        plddt: { label: 'pLDDT (AlphaFold)', theme: 'spa-plddt' },
        bfactor: { label: 'B-factor', theme: 'spa-bfactor' },
        secondary: { label: 'Secondary structure', theme: 'secondary-structure' },
        hydrophobicity: { label: 'Hydrophobicity', theme: 'hydrophobicity' },
        residue: { label: 'Residue name', theme: 'residue-name' },
        element: { label: 'Element', theme: 'element-symbol' },
    };

    function bOf(unit, element) {
        const conf = unit.model && unit.model.atomicConformation;
        return conf && conf.B_iso_or_equiv ? conf.B_iso_or_equiv.value(element) : NaN;
    }
    function lerp(a, b, t) {
        const ch = s => [(s >> 16) & 255, (s >> 8) & 255, s & 255];
        const x = ch(a), y = ch(b);
        return x.map((v, i) => Math.round(v + (y[i] - v) * t)).reduce((acc, v) => (acc << 8) | v, 0);
    }
    function perAtomTheme(name, label, colorOf) {
        const factory = (ctx, props) => ({
            factory, granularity: 'group', preferSmoothing: false, props, description: label,
            color: location => {
                if (location.kind === 'element-location') return colorOf(location.unit, location.element);
                if (location.kind === 'bond-location') return colorOf(location.aUnit, location.aUnit.elements[location.aIndex]);
                return NEUTRAL;
            },
        });
        return { name, label, category: 'protein-spa', factory, getParams: () => ({}), defaultValues: {},
                 isApplicable: ctx => !!ctx.structure };
    }
    function registerThemes(plugin, range) {
        const registry = plugin.representation.structure.themes.colorThemeRegistry;
        const lo = range ? range[0] : 0, hi = range ? Math.max(range[1], range[0] + 1e-3) : 100;
        const themes = [
            perAtomTheme('spa-plddt', 'pLDDT (AlphaFold)', (u, e) => {
                const b = bOf(u, e);
                if (!Number.isFinite(b)) return NEUTRAL;
                for (const [cut, color] of PLDDT) if (b > cut) return color;
                return PLDDT[3][1];
            }),
            perAtomTheme('spa-bfactor', 'B-factor', (u, e) => {
                const b = bOf(u, e);
                if (!Number.isFinite(b)) return NEUTRAL;
                const t = Math.min(1, Math.max(0, (b - lo) / (hi - lo)));
                return t < 0.5 ? lerp(0x2c7bb6, 0xf7f7f7, t * 2) : lerp(0xf7f7f7, 0xd7191c, (t - 0.5) * 2);
            }),
        ];
        for (const theme of themes) {
            const existing = registry.get(theme.name);
            if (existing && existing.name === theme.name) registry.remove(existing);
            registry.add(theme);
        }
    }

    // MolScript: atoms whose source index (position in the loaded PDB) is in `indices`.
    function atomSet(indices) {
        return { head: { name: 'structure-query.generator.atom-groups' }, args: {
            'atom-test': { head: { name: 'core.set.has' }, args: [
                { head: { name: 'core.type.set' }, args: indices },
                { head: { name: 'structure-query.atom-property.core.source-index' }, args: [] }] } } };
    }

    async function create(elementId) {
        if (typeof molstar === 'undefined') throw new Error('Mol* did not load (cdn.jsdelivr.net unreachable?)');
        const viewer = await molstar.Viewer.create(elementId, {
            extensions: [], layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false,
            layoutShowLeftPanel: false, layoutShowLog: false, layoutShowSequence: false,
            viewportShowExpand: false, viewportShowAnimation: false, viewportShowTrajectoryControls: false,
            viewportShowSelectionMode: false, volumeStreamingDisabled: true, viewportBackgroundColor: '#ffffff',
        });
        if (!viewer.plugin.canvas3d) throw new Error('WebGL is not available in this browser');
        viewer.plugin.canvas3d.setProps({ camera: { mode: 'orthographic' } });
        return { viewer, plugin: viewer.plugin, components: [], highlight: null, coords: null, model: null,
                 structure: null, info: null, mode: 'chain' };
    }

    function representationsFor(mode) {
        const theme = (COLOR_MODES[mode] || COLOR_MODES.chain).theme;
        return {
            polymer: [{ type: 'cartoon', color: theme }],
            ligand: [{ type: 'ball-and-stick', color: 'element-symbol', typeParams: { sizeFactor: 0.3 } }],
            lipid: [{ type: 'ball-and-stick', color: 'element-symbol', typeParams: { sizeFactor: 0.15 } }],
            ion: [{ type: 'spacefill', color: 'element-symbol', typeParams: { sizeFactor: 0.6 } }],
            water: [{ type: 'point', color: 'uniform', colorParams: { value: 0x7fb8d8 } }],
        };
    }

    async function buildComponents(s) {
        const builder = s.plugin.builders.structure;
        for (const ref of s.components) await s.plugin.build().delete(ref).commit();
        s.components = [];
        const reps = representationsFor(s.mode);
        for (const [group, indices] of Object.entries(s.info.groups)) {
            if (!indices.length || !reps[group]) continue;
            const component = await builder.tryCreateComponentFromExpression(s.structure, atomSet(indices), `spa-${group}`, { label: group });
            if (!component) continue;
            for (const rep of reps[group]) await builder.representation.addRepresentation(component, rep);
            s.components.push(component.ref);
        }
    }

    async function load(s, pdbText, info, firstFrame) {
        s.info = info;
        registerThemes(s.plugin, info.bfactor_range);
        await s.plugin.clear();
        s.components = []; s.highlight = null; s.coords = null;
        const data = await s.plugin.builders.data.rawData({ data: pdbText, label: info.structure_name });
        const trajectory = await s.plugin.builders.structure.parseTrajectory(data, 'pdb');
        s.model = await s.plugin.builders.structure.createModel(trajectory);
        s.structure = await s.plugin.builders.structure.createStructure(s.model, { name: 'model', params: {} });
        const n = s.model.obj.data.atomicHierarchy.atoms._rowCount;
        if (n !== info.atom_count) throw new Error(`Mol* read ${n} atoms, expected ${info.atom_count}`);
        if (info.frame_count > 1) {
            s.coords = await s.plugin.build().to(s.model).insert(
                molstar.lib.plugin.StateTransforms.Model.ModelWithCoordinates,
                { frameIndex: 0, frameCount: info.frame_count, atomicCoordinateFrame: frameOf(firstFrame, n, 0) }).commit();
        }
        s.mode = info.default_color || 'chain';
        await buildComponents(s);
        if (info.show_cell) await s.plugin.builders.structure.tryCreateUnitcell(s.model);
        s.plugin.managers.camera.reset();
    }

    function frameOf(floats, n, index) {
        return { elementCount: n, time: { value: index, unit: 'step' }, xyzOrdering: { isIdentity: true },
                 x: floats.subarray(0, n), y: floats.subarray(n, 2 * n), z: floats.subarray(2 * n, 3 * n) };
    }

    async function setFrame(s, index, floats) {
        if (!s.coords) return;
        const n = s.info.atom_count;
        if (floats.length !== 3 * n) throw new Error('Frame has the wrong size');
        await s.plugin.build().to(s.coords).update({ frameIndex: index, frameCount: s.info.frame_count,
            atomicCoordinateFrame: frameOf(floats, n, index) }).commit({ doNotLogTiming: true, canUndo: false });
    }

    async function setColor(s, mode) {
        if (!COLOR_MODES[mode]) throw new Error(`Unknown colour mode ${mode}`);
        s.mode = mode;
        await buildComponents(s);
        if (s.highlight) await highlight(s, s.highlight.atoms, null, s.highlight.context);
    }

    async function clearHighlight(s) {
        if (s.highlight) for (const ref of s.highlight.refs) await s.plugin.build().delete(ref).commit();
        s.highlight = null;
    }

    // atoms: the flagged atoms (magenta); context: surrounding residues drawn as element-coloured sticks.
    async function highlight(s, atoms, focus, context) {
        await clearHighlight(s);
        if ((!atoms || !atoms.length) && (!context || !context.length)) return;
        const builder = s.plugin.builders.structure;
        const refs = [];
        const add = async (indices, key, rep) => {
            if (!indices || !indices.length) return;
            const component = await builder.tryCreateComponentFromExpression(s.structure, atomSet(indices), key, { label: key });
            if (!component) return;
            await builder.representation.addRepresentation(component, rep);
            refs.push(component.ref);
        };
        await add(context, 'spa-context', { type: 'ball-and-stick', color: 'element-symbol', typeParams: { sizeFactor: 0.22 } });
        await add(atoms, 'spa-highlight', { type: 'ball-and-stick', color: 'uniform', colorParams: { value: 0xe0119d },
                                            typeParams: { sizeFactor: context && context.length ? 0.42 : 0.35 } });
        s.highlight = { refs, atoms, context };
        if (focus) s.plugin.managers.camera.focusSphere({ center: focus.center, radius: focus.radius }, { durationMs: 300 });
    }

    function resetCamera(s) { s.plugin.managers.camera.reset(); }

    global.SpaViewer = { COLOR_MODES, create, load, setFrame, setColor, highlight, clearHighlight, resetCamera };
})(window);
