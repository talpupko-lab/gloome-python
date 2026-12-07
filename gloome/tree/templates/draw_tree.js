    let jsonTreeData = null
    let JSON_DATA = getTreeData()
    // Single-position view of the interactive tree: null = all positions, otherwise a POS (0-based, as in the tables).
    let treePosition = null;
    // Zoom / pan of the tree, kept while the same tree is redrawn in the same layout (e.g. another position).
    let treeZoom = null;
    let treeZoomRadial = null;
    // Same colours as BinaryMapping.svg for the states; branch colours for the gain / loss events.
    const POSITION_STATE_COLORS = {'1': `salmon`, '0': `snow`};
    const POSITION_MISSING_COLOR = `silver`;
    const POSITION_EVENT_COLORS = {'G': `forestgreen`, 'L': `crimson`, 'P': `lightsalmon`, 'A': `gainsboro`};
    const POSITION_EVENT_NAMES = {'G': `gain`, 'L': `loss`, 'P': `presence kept`, 'A': `absence kept`};
    // Branch labels give the gain / loss probability from this value on (the cut-off of BranchPositionProbabilities.tsv).
    const POSITION_PROBABILITY_LABEL_MIN = 0.05;
    // With one position shown, the rectangular tree starts this far right, so the legend does not cover it.
    const POSITION_LEGEND_SPACE = 70;
    // Hovering shows at most this many positions; longer tables make the browser stall. Clicking shows all of them.
    const TOOLTIP_MAX_POSITIONS = 300;

    function getTreeData() {
        const element = document.getElementById('tree-json-data');
        if (!element) return window._cachedTreeData;

        window._cachedTreeData = JSON.parse(element.textContent);

        element.remove();
        return window._cachedTreeData;
    }


    function showAlert(message, duration = 6000, variant = 1) {
        showMessage(message, variant)
        setTimeout(() => {
            showMessage(``, -1);
        }, duration);
    }

    function showMessage(message = null, variant = 1) {
        let alerts = document.getElementById('alerts');
        let elementNames = [`divInfo`, `divDanger`, `divWarning`, `divSuccess`, `divSecondary`, `divLight`, `divDark`, `divPrimary`];
        let classes = [`fixed-center`, `h-30`, `w-30`];
        classes.forEach(currentClass => {
            if (variant >= 0) {
                alerts.classList.add(currentClass);
            } else {
                alerts.classList.remove(currentClass);
            }
        });
        for (let i = 0; i < elementNames.length; i++) {
            let visible = variant === i;
            let element = setVisibility(elementNames[i], visible);
            element.innerHTML = visible ? message : ``;
        }
    }

    function getNodeStyle(d, nodeType, mode = 0, sizeFactor = 1){
        const sizes = [
            Math.trunc(20 / sizeFactor),
            Math.trunc(15 / sizeFactor),
            Math.trunc(10 / sizeFactor)
        ];

        const sizes_with_side = [2 + sizes[0], 2 + sizes[1], 2 + sizes[2]];

        const answers = [
            ["crimson", "darkorange", "forestgreen"],
            ["coral", "gold", "limegreen"],
            sizes,
            sizes_with_side
        ];    if (nodeType === "root"){
            return answers[mode][0];
        }
        else if (d.children && nodeType !== "root") {
            return answers[mode][1];
        }
        else {
            return answers[mode][2];
        }
    }

    // sequenceLength columns are shown, numbered from firstIndex (a single position: sequenceLength 1, firstIndex POS).
    function drawInformation(jsonData, sortingList, summary = true, mode = 0, sequenceLength = 0, firstIndex = 0,
                             maxPositions = Infinity) {
        const fullColorList = ['crimson', 'orangered', 'darkorange', 'gold', 'yellowgreen', 'forestgreen', 'mediumturquoise',
            'dodgerblue', 'slateblue', 'darkviolet'];
        const shortColorList = {'A': 'crimson', 'L': 'darkorange', 'G': 'forestgreen', 'P': 'slateblue'}
        const headersForShortColorList = ['Ancestral Comparison', ]
        const informationObjects = ['Node', 'Branch']
        let table;
        let result = '';

        sortingList.forEach(header => {
            let value = ``;
            let jsonValue = jsonData[header];
            result += `<tr><th class="p-2 w-auto tborder-2">${header}</th>`;
            if (typeof jsonValue === 'object' && !headersForShortColorList.includes(header))
                {Object.values(jsonValue).slice(0, maxPositions).forEach(i => {
                    value += `<td style="color: ${fullColorList[getInteger(getShownCharacter(i))]}" class="w-auto text-center">${i}</td>`;
                    })
                }
            else if (typeof jsonValue === 'object' && headersForShortColorList.includes(header))
                {Object.values(jsonValue).slice(0, maxPositions).forEach(i => {
                    value += `<td style="color: ${shortColorList[getShownCharacter(i)]}" class="w-auto text-center">${i}</td>`;
            }
                )}
            else {value = `<td class="w-auto text-center">${jsonValue}</td>`}
            result += `<th class="p-2 w-auto">${value}</th></tr>`;
        });

        result += `<tr>`;
        if (sequenceLength > 0) {
            result += `<th class="p-2 w-auto tborder-2">Index</th>`;
            result += `<th class="p-2 w-auto"></th>`;
            for (let i = 0; i < Math.min(sequenceLength, maxPositions); i++) {
                result += `<td style="color: darkcyan"  class="w-auto text-center">${firstIndex + i}</td>`;
            }
        }
        result += `</tr>`;
        if (sequenceLength > maxPositions) {
            result += `<tr><td colspan="2" class="p-2 w-auto text-secondary">Positions 0-${maxPositions - 1} of ${sequenceLength}; click for all of them.</td></tr>`;
        }

        if (summary) {
            table = `<details open>
            <summary class="w-100 form-control btn btn-outline-success bg-success-subtle text-success border-0 rounded-pill">
            <span class="arrow">▼</span>
            ${informationObjects[mode]} information
            </summary><table class="w-97 m-3 p-4 h7">${result}</table></details>`
        } else {
            table = `<table class="w-60 h8">${result}</table>`;
        }
        return table;
    }

    function getInteger(data) {
        let result = Math.trunc(Number(data) * 10)
        return result === 10 ? 9 : result
    }

    function getShownCharacter(cell) {
        return typeof cell === `string` && cell.endsWith(`)`) ? cell.charAt(cell.length - 2) : cell
    }

    function setVisibility(id = 'result', visible = true) {
        let element = document.getElementById(id)
        if (visible) {
            element.style.visibility = `visible`;
        } else {
            element.style.visibility = `hidden`;
        }

        return element
    }

    function setDisplay(id = 'result', visible = true) {
        let element = document.getElementById(id)
        if (visible) {
            element.style.display = `flex`;
        } else {
            element.style.display = `none`;
        }

        return element
    }

    function delayedWrapper(id = 'wrapper', visible = true, duration = 7500) {
        setWrapper(id, visible)
        setTimeout(() => {
            setWrapper(id, !visible)
        }, duration);
    }

    function setWrapper(id = 'wrapper', visible = true) {
        let wrapper = document.getElementById(id)
        setDisplay(id, visible)
        if (visible) {
            wrapper.innerHTML =
                `<div class="scroll-text text-info text-center">Scroll to down</div>
                    <div class="aarrow one">
                        <div class="m-2">
                            <svg xmlns="http://www.w3.org/2000/svg" height='36px' viewBox="0 -960 960 960" width='36px' fill="lightskyblue">
                                <path d="m480-320 160-160-56-56-64 64v-168h-80v168l-64-64-56 56 160 160Zm0 240q-83 0-156-31.5T197-197q-54-54-85.5-127T80-480q0-83 31.5-156T197-763q54-54 127-85.5T480-880q83 0 156 31.5T763-763q54 54 85.5 127T880-480q0 83-31.5 156T763-197q-54 54-127 85.5T480-80Zm0-80q134 0 227-93t93-227q0-134-93-227t-227-93q-134 0-227 93t-93 227q0 134 93 227t227 93Zm0-320Z"/>
                            </svg>
                        </div>
                    </div>
                    <div class="aarrow two">
                        <div class="m-2">
                            <svg xmlns="http://www.w3.org/2000/svg" height='36px' viewBox="0 -960 960 960" width='36px' fill="lightskyblue">
                                <path d="m480-320 160-160-56-56-64 64v-168h-80v168l-64-64-56 56 160 160Zm0 240q-83 0-156-31.5T197-197q-54-54-85.5-127T80-480q0-83 31.5-156T197-763q54-54 127-85.5T480-880q83 0 156 31.5T763-763q54 54 85.5 127T880-480q0 83-31.5 156T763-197q-54 54-127 85.5T480-80Zm0-80q134 0 227-93t93-227q0-134-93-227t-227-93q-134 0-227 93t-93 227q0 134 93 227t227 93Zm0-320Z"/>
                            </svg>
                        </div>
                    </div>
                </div>`
        } else {
            wrapper.innerHTML = ``
        }
    }

    function setLoader(id = 'result', loaderOn = true) {
        let loader = document.getElementById('loader')
        setVisibility(`result`, !loaderOn)

        if (loaderOn) {
            loader.innerHTML =
                `<div id="loaderCube" class="loaderCube m-9 d-flex gap-2">${'<span></span>'.repeat(4)}</div>`
            loader.classList.add("fixed-center")
        } else {
            loader.innerHTML = ``
            loader.classList.remove("fixed-center")
        }
    }

    function valueAtPosition(value, position) {
        return Array.isArray(value) ? value[position] : value;
    }

    // The node / branch record with every per-position list cut down to the one position.
    function recordAtPosition(record, position) {
        const result = {};
        Object.entries(record).forEach(([key, value]) => {
            result[key] = Array.isArray(value) ? [value[position]] : value;
        });
        return result;
    }

    function getSequenceLength(jsonData = jsonTreeData) {
        return jsonData ? jsonData[6][`Sequence length`] : 0;
    }

    function setTreeControls(enabled = true) {
        const position = document.getElementById(`treePosition`);
        position.disabled = !enabled;
        position.max = enabled ? Math.max(getSequenceLength() - 1, 0) : ``;
        position.value = treePosition === null ? `` : treePosition;
        document.getElementById(`treePositionClear`).disabled = !enabled || treePosition === null;
        document.getElementById(`saveTreePng`).disabled = !enabled;
    }

    function setTreePosition(position = null) {
        treePosition = position;
        if (jsonTreeData !== null) {
            reDrawPhylogeneticTree();
        } else {
            setTreeControls(false);
        }
    }

    function onChangingTreePosition() {
        const element = document.getElementById(`treePosition`);
        const text = element.value.trim();
        if (text === ``) {
            setTreePosition(null);
            return;
        }
        const lastPosition = getSequenceLength() - 1;
        let position = Number(text);
        if (!Number.isInteger(position) || position < 0 || position > lastPosition) {
            showAlert(`The position must be a whole number from 0 to ${lastPosition} (POS, as in the result tables).`);
            position = Number.isFinite(position) ? Math.min(Math.max(Math.round(position), 0), lastPosition) : null;
        }
        setTreePosition(position);
    }

    function saveTreeAsPng(pixelRatio = 3) {
        const svgElement = document.querySelector(`#tree svg`);
        if (!svgElement) {
            showAlert(`There is no tree to save yet.`);
            return;
        }
        const {width, height} = svgElement.getBoundingClientRect();
        const clone = svgElement.cloneNode(true);
        clone.setAttribute(`xmlns`, `http://www.w3.org/2000/svg`);
        clone.setAttribute(`width`, `${width}`);
        clone.setAttribute(`height`, `${height}`);
        clone.removeAttribute(`style`);
        const source = new XMLSerializer().serializeToString(clone);

        const image = new Image();
        image.onload = () => {
            const canvas = document.createElement(`canvas`);
            canvas.width = Math.round(width * pixelRatio);
            canvas.height = Math.round(height * pixelRatio);
            const context = canvas.getContext(`2d`);
            context.fillStyle = `white`;
            context.fillRect(0, 0, canvas.width, canvas.height);
            context.drawImage(image, 0, 0, canvas.width, canvas.height);
            canvas.toBlob(blob => {
                if (!blob) {
                    showAlert(`The tree view could not be converted to PNG.`);
                    return;
                }
                const url = URL.createObjectURL(blob);
                const link = document.createElement(`a`);
                link.href = url;
                link.download = treePosition === null ? `tree_view.png` : `tree_view_POS_${treePosition}.png`;
                document.body.appendChild(link);
                link.click();
                link.remove();
                setTimeout(() => URL.revokeObjectURL(url), 1000);
            }, `image/png`);
        };
        image.onerror = () => showAlert(`The tree view could not be converted to PNG.`);
        image.src = `data:image/svg+xml;charset=utf-8,${encodeURIComponent(source)}`;
    }

    function drawPositionLegend(svgRoot, origin, position) {
        const items = [
            ...Object.entries(POSITION_STATE_COLORS).map(([state, color]) => ({shape: `circle`, color, text: `state ${state}`})),
            {shape: `circle`, color: POSITION_MISSING_COLOR, text: `missing`},
            ...[`G`, `L`, `P`, `A`].map(event => ({shape: `line`, color: POSITION_EVENT_COLORS[event], text: POSITION_EVENT_NAMES[event]})),
        ];
        const rowHeight = 11;
        const legend = svgRoot.append(`g`)
            .attr(`class`, `position-legend`)
            .attr(`transform`, `translate(${origin[0] + 4}, ${origin[1] + 4})`);
        legend.append(`rect`)
            .attr(`width`, 92)
            .attr(`height`, rowHeight * (items.length + 1) + 10)
            .attr(`rx`, 4)
            .style(`fill`, `white`)
            .style(`fill-opacity`, .85)
            .style(`stroke`, `gainsboro`);
        legend.append(`text`)
            .attr(`x`, 6)
            .attr(`y`, 13)
            .style(`font-size`, `10px`)
            .style(`font-family`, `sans-serif`)
            .style(`font-weight`, `bold`)
            .style(`fill`, `black`)
            .text(`POS ${position}`);
        items.forEach((item, i) => {
            const y = 13 + rowHeight * (i + 1);
            if (item.shape === `circle`) {
                legend.append(`circle`)
                    .attr(`cx`, 12)
                    .attr(`cy`, y - 3)
                    .attr(`r`, 4)
                    .style(`fill`, item.color)
                    .style(`stroke`, `steelblue`);
            } else {
                legend.append(`line`)
                    .attr(`x1`, 6)
                    .attr(`x2`, 18)
                    .attr(`y1`, y - 3)
                    .attr(`y2`, y - 3)
                    .style(`stroke`, item.color)
                    .style(`stroke-width`, 3);
            }
            legend.append(`text`)
                .attr(`x`, 24)
                .attr(`y`, y)
                .style(`font-size`, `9px`)
                .style(`font-family`, `sans-serif`)
                .style(`fill`, `black`)
                .text(item.text);
        });
    }

    function drawPhylogeneticTree() {
        const margin = { top: 20, right: 40, bottom: 20, left: 40 };
        const width = 600 - margin.left - margin.right;
        const height = 400 - margin.top - margin.bottom;
        const cx = width * .5;
        const cy = height * .5;
        const radius = Math.min(cx, cy);
        let scale = .9;
        const jsonData = JSON_DATA
        const sizeFactor = jsonData[3][`Size factor`]
        const isRadial = document.getElementById(`isRadialTree`);
        const showDistance = document.getElementById(`showDistanceToParent`);
        const isRadialTree = isRadial.checked;
        const showDistanceToParent = showDistance.checked;
        if (jsonData !== jsonTreeData) {
            treePosition = null;  // a new result starts with all positions
        }
        if (jsonData !== jsonTreeData || isRadialTree !== treeZoomRadial) {
            treeZoom = null;  // a new tree or another layout starts from the default view
        }
        treeZoomRadial = isRadialTree;
        jsonTreeData = jsonData
        const sequenceLength = jsonData[6][`Sequence length`];
        const position = treePosition;
        const byPosition = position !== null;
        setTreeControls(true);

        const nodeRecord = name => byPosition ? recordAtPosition(jsonData[1][name], position) : jsonData[1][name];
        const branchRecord = name => byPosition ? recordAtPosition(jsonData[4][name], position) : jsonData[4][name];
        const nodeState = name => getShownCharacter(valueAtPosition(jsonData[1][name][`Sequence`], position));
        const nodeFill = d => byPosition ? POSITION_STATE_COLORS[nodeState(d.data.name)] ?? POSITION_MISSING_COLOR
            : getNodeStyle(d, jsonData[1][d.data.name][`Node type`], 0, sizeFactor);
        const branchEvent = d => getShownCharacter(valueAtPosition(jsonData[1][d.target.data.name][`Ancestral Comparison`], position));
        const branchStroke = d => byPosition ? POSITION_EVENT_COLORS[branchEvent(d)] ?? `silver` : `silver`;
        const branchWidth = d => byPosition && [`G`, `L`].includes(branchEvent(d)) ? 3 : 1.5;
        const informationArguments = byPosition ? [1, position] : [sequenceLength, 0];

        const tree = d3.tree()
        if (isRadialTree) {
            tree.size([2 * Math.PI, radius])
                .separation((a, b) => (a.parent === b.parent ? 1 : 2) / a.depth);
        } else {
            tree.size([height, width - (byPosition ? POSITION_LEGEND_SPACE : 0)]);
        }

        const root = tree(d3.hierarchy(jsonData[0])
            .sort((a, b) => d3.ascending(a.data.name, b.data.name)));
        if (byPosition && !isRadialTree) {
            root.each(d => { d.y += POSITION_LEGEND_SPACE; });
        }

        const svgRoot = d3.select(`#tree`)
            .append(`svg`)
            .attr(`width`, width + margin.left + margin.right)
            .attr(`height`, height + margin.top + margin.bottom)
            .attr(`viewBox`, isRadialTree ? [-cx, -cy, width, height] : [0, 0, width, height])
            .attr(`style`, `width: 100%; height: 100%;`);
        const svg = svgRoot.append(`g`);
        const zoom = d3.zoom().on(`zoom`, function (event) {
            treeZoom = event.transform;
            svg.attr(`transform`, event.transform);
        });
        // The zoom starts from the default view, so the first drag / pinch no longer jumps.
        svgRoot.call(zoom)
            .call(zoom.transform, treeZoom ?? d3.zoomIdentity.translate(margin.left, margin.top).scale(scale));

        const links = svg.selectAll(`.link`)
            .data(root.links())
            .enter().append(`path`)
            .attr(`class`, `link`);
        links
            .attr(`d`, isRadialTree ? d3.linkRadial().angle(d => d.x).radius(d => d.y) : d3.linkHorizontal().x(d => d.y).y(d => d.x))
            .style(`fill`, `none`)
            .style(`stroke`, branchStroke)
            .style(`stroke-width`, branchWidth)
            .on(`mouseover`, function(event, d) {
                d3.select(this)
                    .style(`stroke`, `maroon`)
                d3.select(`#tooltip`)
                    .style(`left`, `${event.pageX + 10}px`)
                    .style(`top`, `${event.pageY - 20}px`)
                    .style(`opacity`, .9)
                    .style(`visibility`,  `visible`)
                    .html(drawInformation(branchRecord(d.target.data.name), jsonData[5][`List for sorting`], false, 1, ...informationArguments, TOOLTIP_MAX_POSITIONS));
            })
            .on(`mouseout`, function(event, d) {
                d3.select(this)
                    .style(`stroke`, branchStroke(d))
                d3.select(`#tooltip`)
                    .style(`opacity`, 0)
                    .style(`visibility`,  `hidden`);
            })
            .on(`click`, function(event, d) {
                document.getElementById('branchInfo').innerHTML = drawInformation(branchRecord(d.target.data.name), jsonData[5][`List for sorting`], true, 1, ...informationArguments);
                delayedWrapper();
            });

        if (byPosition) {
            // Gain / loss probability of the position on each branch, just before the child node, where the branch is
            // straight. Rectangular tree: on the side away from the incoming curve (so sister branches' labels point
            // away from each other). Radial tree: running toward the centre, on the child's side of the circle. A white
            // outline keeps the numbers readable where a branch passes behind them.
            const branchProbabilities = d => {
                const branch = jsonData[4][d.target.data.name] ?? {};
                return [Number(valueAtPosition(branch[`Gain probability`], position)),
                        Number(valueAtPosition(branch[`Loss probability`], position))];
            };
            const branchLabel = d => {
                const [gain, loss] = branchProbabilities(d);
                const parts = [];
                if (gain >= POSITION_PROBABILITY_LABEL_MIN) parts.push(`G ${gain.toFixed(2)}`);
                if (loss >= POSITION_PROBABILITY_LABEL_MIN) parts.push(`L ${loss.toFixed(2)}`);
                return parts.join(` `);
            };
            const labelSize = Math.max(3, Math.trunc(10 / sizeFactor));
            // The distance to parent, when shown, sits just left of the node: keep the label one step further away.
            const labelShift = showDistanceToParent && !isRadialTree ? Math.trunc(5 / sizeFactor) : 0;
            const labelAbove = -Math.max(2, Math.trunc(3 / sizeFactor)) - labelShift;
            const childRadius = d => getNodeStyle(d.target, jsonData[1][d.target.data.name][`Node type`], 2, sizeFactor);
            const comesFromAbove = d => d.source.x < d.target.x;
            const onRightHalf = d => Math.sin(d.target.x) >= 0;
            const branchAnchor = d => isRadialTree
                ? d3.pointRadial(d.target.x, Math.max(d.target.y - childRadius(d) - 3, d.source.y))
                : [d.target.y - childRadius(d) - 3, d.target.x];
            svg.selectAll(`.branch-label`)
                .data(root.links().filter(d => branchLabel(d) !== ``))
                .enter().append(`text`)
                .attr(`class`, `branch-label`)
                .attr(`x`, d => branchAnchor(d)[0])
                .attr(`y`, d => branchAnchor(d)[1])
                .attr(`dy`, d => isRadialTree ? `.35em` : comesFromAbove(d) ? labelSize + labelShift : labelAbove)
                .style(`font-size`, labelSize)
                .style(`font-family`, `sans-serif`)
                .style(`font-weight`, `bold`)
                .style(`text-anchor`, d => !isRadialTree || onRightHalf(d) ? `end` : `start`)
                .style(`paint-order`, `stroke`)
                .style(`stroke`, `white`)
                .style(`stroke-width`, Math.max(1, labelSize / 3))
                .style(`stroke-linejoin`, `round`)
                .style(`pointer-events`, `none`)
                .style(`fill`, d => branchProbabilities(d)[0] >= branchProbabilities(d)[1]
                    ? POSITION_EVENT_COLORS[`G`] : POSITION_EVENT_COLORS[`L`])
                .text(branchLabel);
            drawPositionLegend(svgRoot, isRadialTree ? [-cx, -cy] : [0, 0], position);
        }
        const nodes = svg.selectAll(`.node`)
            .data(root.descendants())
            .enter().append(`g`)
            .attr(`class`, `node`)
            .attr(`transform`, isRadialTree ? d => `rotate(${d.x * 180 / Math.PI - 90}) translate(${d.y},0)` : d => `translate(${d.y}, ${d.x})`);

        nodes
            .append(`circle`)
            .attr(`r`, d => getNodeStyle(d, jsonData[1][d.data.name][`Node type`], 2, sizeFactor))
            .style(`fill`, nodeFill)
            .style(`stroke`, `steelblue`)
            .style(`stroke-width`, 2)
            .on(`mouseover`, function(event, d) {
                d3.select(this)
                    .style(`fill`, byPosition ? nodeFill(d) : getNodeStyle(d, jsonData[1][d.data.name][`Node type`], 1, sizeFactor))
                    .attr(`r`, getNodeStyle(d, jsonData[1][d.data.name][`Node type`], 3, sizeFactor))
                d3.select(`#tooltip`)
                    .style(`left`, `${event.pageX + 10}px`)
                    .style(`top`, `${event.pageY - 20}px`)
                    .style(`opacity`, .9)
                    .style(`visibility`,  `visible`)
                    .html(drawInformation(nodeRecord(d.data.name), jsonData[2][`List for sorting`], false, 0, ...informationArguments, TOOLTIP_MAX_POSITIONS));
            })
            .on(`mouseout`, function(event, d) {
                d3.select(this)
                    .style(`fill`, nodeFill(d))
                    .attr(`r`, getNodeStyle(d, jsonData[1][d.data.name][`Node type`], 2, sizeFactor))
                d3.select(`#tooltip`)
                    .style(`opacity`, 0)
                    .style(`visibility`,  `hidden`);
            })
            .on(`click`, function(event, d) {
                document.getElementById('nodeInfo').innerHTML = drawInformation(nodeRecord(d.data.name), jsonData[2][`List for sorting`], true, 0, ...informationArguments);
                delayedWrapper();
            });

        if (byPosition) {
            // State of the position above each node; for ancestral nodes also the probability of that state.
            nodes
                .append(`text`)
                .attr(`class`, `node-state-label`)
                .style(`font-size`, Math.max(3, Math.trunc(10 / sizeFactor)))
                .style(`font-family`, `sans-serif`)
                .style(`text-anchor`, `middle`)
                .style(`pointer-events`, `none`)
                .style(`fill`, `dimgray`)
                .attr(`dy`, d => -getNodeStyle(d, jsonData[1][d.data.name][`Node type`], 2, sizeFactor) - 2)
                .text(d => {
                    const record = jsonData[1][d.data.name];
                    const state = valueAtPosition(record[`Sequence`], position);
                    if (d.children) {
                        const probability = Number(valueAtPosition(record[`Probability coefficient`], position));
                        return Number.isFinite(probability) ? `${state} (${probability.toFixed(2)})` : `${state}`;
                    }
                    return `${state}`;
                });
        }

        nodes
            .append(`text`)
            .style(`font-size`, d => !d.children ? Math.trunc(12 / sizeFactor) : Math.trunc(16 / sizeFactor))
            .style(`font-family`, `Verdana`)
            .style(`text-anchor`, d => d.children ? `start` : `start`)
            .style(`font-weight`, d => !d.children ? `normal` : `bold`)
            .style(`fill`, function(d) {
                if (jsonData[1][d.data.name][`Node type`] === `root`) { return `maroon` }
                else if (jsonData[1][d.data.name][`Node type`] === `node`) { return `navy` }
                else { return `black` }
            })
            .attr(`dy`, d => !d.children ? Math.trunc(3 / sizeFactor) : Math.trunc(6 / sizeFactor))
            .attr(`dx`, d => !d.children ? Math.trunc(18 / sizeFactor) : Math.trunc(24 / sizeFactor))
            .text(d => d.data.name);
        if (showDistanceToParent) {
            nodes
                .append(`text`)
                .style(`font-size`, Math.trunc(10 / sizeFactor))
                .style(`font-family`, `sans-serif`)
                .style(`text-anchor`, `end`)
                .style(`font-weight`, `normal`)
                .style(`fill`, `darkcyan`)
                .attr(`dy`, d => !d.children ? Math.trunc(3 / sizeFactor) : Math.trunc(6 / sizeFactor))
                .attr(`dx`, d => !d.children ? -Math.trunc(18 / sizeFactor) : -Math.trunc(24 / sizeFactor))
                .text(d => jsonData[1][d.data.name][`Node type`] !== `root` ? `[${parseFloat(d.data.distance)}]` : ``);
        }
        // Branch labels on top of the nodes (in the radial tree the middle of a short branch can be under a node).
        svg.selectAll(`.branch-label`).raise();
    }

    function reDrawPhylogeneticTree() {
        if (jsonTreeData !== null){
            setVisibility(`result`, true);
            setLoader(`result`, false);
            showMessage(``, -1);
            document.getElementById(`tree`).innerText = ``;
            drawPhylogeneticTree(jsonTreeData);
        }
    }