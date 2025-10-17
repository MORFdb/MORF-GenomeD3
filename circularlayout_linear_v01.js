/* 

These functions are for drawing a circular representation of a
single or multiple linear chromosomes, drawn as a circle with gaps.

Source code is based on the circular plot of GenomeD3 library (formerly islandViewer)
with modifications for drawing each chromosome as a separate segment
of the overall circle.

Can be used in combination with the linear layout.

See: 
https://bl.ocks.org/lairdm/6a770c94c6793eee660d
https://gist.github.com/lairdm/6a770c94c6793eee660d


*/


var linearChromosomeDefaults = {
    radius: 5,
    w: 600,
    h: 600,
    factor: 1,
    factorLegend: .85,
    TranslateX: 0,
    TranslateY: 0,
    ExtraWidthX: 150,
    ExtraWidthY: 150,
    radians: 2 * Math.PI,
    spacing: 100000,
    legend_spacing: 5,
    min_radians: .02 * Math.PI,
    dragresize: false,
    movecursor: false,
    gapRadians: 0.1,
    totalGapRadians: 2/8*Math.PI,
};


function linearChromosome(layout) {
    
    //===== setup universal options
    this.layout = layout;
    
    // copy defaut values
    if('undefined' !== typeof layout) {
        // Copy over any defaults not passed in
        // by the user
        for(var i in linearChromosomeDefaults) {
            if('undefined' == typeof layout[i]) {
                this.layout[i] = linearChromosomeDefaults[i];
            }
        }
    }
    this.layout.genomesize = this.layout.sizesArray.reduce(function(t,n){return t+n;})
    // define some useful constants
    this.layout.w2 = this.layout.w / 2;
    this.layout.h2 = this.layout.h / 2;
    this.layout.PI2 = Math.PI/2;
    this.layout.radius = this.layout.factor*Math.min(this.layout.w2, this.layout.h2);
    this.layout.nChromosomes = this.layout.tracksArray.length;
    //this.layout.totalGapRadians = this.layout.nChromosomes * this.layout.gapRadians;
    
    // set gap sizes
    if(this.layout.nChromosomes == 1){
        this.layout.totalGapRadians = 2/8*Math.PI;
        this.layout.gapRadians = 2/8*Math.PI;
    } else {
        // if multiple make sure gaps are big enough
        var min_gap = 0.05;
        var gap_per_chrom = this.layout.totalGapRadians / this.layout.nChromosomes;
        this.layout.gapRadians = gap_per_chrom>min_gap?gap_per_chrom:min_gap
        this.layout.totalGapRadians = this.layout.gapRadians*this.layout.nChromosomes;
    }
    this.layout.radians_pre_bp = (2*Math.PI - this.layout.totalGapRadians) / this.layout.genomesize;
    this.layout.min_bp_per_slice = this.layout.min_radians / this.layout.radians_pre_bp;
    this.layout.min_bp_per_slice_half = this.layout.min_bp_per_slice/2;

    // setup the container 
    if('undefined' == typeof layout.plotid) {
        this.layout.plotid = layout.container.slice(1);
    }
    this.layout.containerid = layout.container.slice(1);
    d3.select(layout.container).select("svg").remove();
    this.container = d3.select(layout.container)
        .append("svg")  
        .attr("id", function() { return layout.container.slice(1) + "_svg"; })
        .attr("width", this.layout.w+this.layout.ExtraWidthX)
        .attr("height", this.layout.h+this.layout.ExtraWidthY); 

    // centre the container
    var genome_plus_gaps = 1/(this.layout.radians_pre_bp) * this.layout.radians;
    this.xScale = d3.scale.linear()
        .range([0,this.layout.radians])
        .domain([0, this.layout.genomesize]);

    this.layout.TranslateX = this.xScale(this.layout.w/2)+this.layout.ExtraWidthX/2
    this.layout.TranslateY = this.xScale(this.layout.h/2)+this.layout.ExtraWidthY/2 
    
    // add the main group
    this.g = this.container.append("g")
        .attr("id", function() { return layout.container.slice(1) + "_g"; })
        .attr("transform", "translate(" + this.layout.TranslateX + "," + this.layout.TranslateY + ")");

    // Add the double click functionality
    this.container.on("dblclick", function(d,i) {
        if('undefined' !== typeof this.layout.dblclick) {
            var main_g = this.g.node();
            var mouseX = d3.mouse(main_g)[0] - layout.w2;
            var mouseY = -(d3.mouse(main_g)[1] - layout.h2);
            var pos = this.posFromXY(mouseX,mouseY)
            if(pos){
                var fn = window[this.layout.dblclick];
                if('object' ==  typeof fn) {
                    return fn.ondblclick(pos);
                } else if('function' == typeof fn) {
                    return fn(pos);
                }
            }
        } else {
            null;
        }
    }.bind(this));


    // add defs for symbols
    this.defs = this.g.append("defs");

    this.defs.append('svg:marker')
        .attr('id', 'end-arrow')
        .attr('viewBox', '0 -5 10 10')
        .attr('refX', 6)
        .attr('markerWidth', 7)
        .attr('markerHeight', 7)
        .attr('orient', 'auto')
        .append('svg:path')
        .attr('d', 'M0,-5L10,0L0,5')
        .attr('class', "move-cross");

    this.defs.append('svg:marker')
        .attr('id', 'start-arrow')
        .attr('viewBox', '0 -5 10 10')
        .attr('refX', 4)
        .attr('markerWidth', 7)
        .attr('markerHeight', 7)
        .attr('orient', 'auto')
        .append('svg:path')
        .attr('d', 'M10,-5L0,0L10,5')
        .attr('class', "move-cross");
        //    .attr('fill', '#000');

    if (!d3.select("#genomed3-attribution")[0][0]){
        if (d3.select("#plotbody")[0][0]){
            var location = "#plotbody"
        } else {
            var location = this.layout.container
        }
        d3.select(location)
            .append("p")
            .attr("id","genomed3-attribution")
            .attr("class","text-xs text-gray-500")
            .html("This genome plot uses a modified version of <a href='https://github.com/brinkmanlab/GenomeD3Plot'>GenomeD3Plot</a>, distributed under the <a href='https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html'>GNU GPL 2.0</a>. Source code available at <a href='https://github.com/MORFdb/MORF-GenomeD3'>MORF GenomeD3</a>.")
    }
    
    //===== setup chromosome specific options
    // add each config to an array
    this.configs = [];
    var tracksArr = this.layout.tracksArray;
    var sizesArr = this.layout.sizesArray;
    var labelsArr = this.layout.labelsArray;
    var start_radians = 0;
    for(var n=0;n<tracksArr.length;n++){
        var cfg = {}
        var tracks = tracksArr[n]
        
        // copy master layout to each chromosome piece
        var layout = JSON.parse(JSON.stringify(this.layout)); // copy universal layout for each chrom
        delete layout.tracksArray; // dont need to copy these
        delete layout.sizesArray;
        delete layout.labelsArray;
        layout.numTracks = tracks.length; 
        layout.trackSize = sizesArr[n]
        layout.labels = labelsArr[n]

        // set the offset if there is only a single chromosomes
        if(tracksArr.length==1){
            layout.startAngle = layout.totalGapRadians/2;
        } else{
            layout.startAngle = start_radians;
        }
        layout.endAngle = layout.startAngle + (layout.trackSize * layout.radians_pre_bp);

        // scale to convert bp positions to correct angle
        layout.bp2Radians = d3.scale.linear()
            .range([layout.startAngle,layout.endAngle])
            .domain([0, layout.trackSize]);
        
        // add group for each chomosome
        layout.g = this.g.append("g")
            .attr("id","chr"+n+"_g")
            .attr("class","chr")
        layout.plotid = "chr"+n+"_g";

        cfg.tracks = tracks;
        cfg.layout = layout;
        this.configs.push(cfg)

        // add a gap before the next one starts
        start_radians = layout.endAngle + layout.gapRadians;

        //===== Draw the axes
        this.drawAxis(n);

        //===== Draw the tracks
        for(var i=0; i < cfg.tracks.length; i++) {
            if("undefined" !== cfg.tracks[i].skipCircular
                &&  cfg.tracks[i].skipCircular == true) {
                continue;
            }
            if('undefined' !== typeof cfg.tracks[i].visible) {
                if(! cfg.tracks[i].visible) {
                    continue;
                }
            } else {
                // If the user didn't set visible,
                // then it's visible.
                cfg.tracks[i].visible = true;
            }

            // We're going to see what type of tracks we have
            // and dispatch them appropriately

            switch(cfg.tracks[i].trackType) {
            case "plot":
                //this.configs[n].tracks[i].rad_per_elem = this.configs[n].tracks[i].bp_per_element*this.layout.radians_pre_bp;
                this.drawPlot(n,i);
                break;
            case "area-plot":
                //this.configs[n].tracks[i].rad_per_elem = this.configs[n].tracks[i].bp_per_element*this.layout.radians_pre_bp;
                this.drawAreaPlot(n,i);
                break;
            case "track":
                this.drawTrack(n,i);
                break;
            case "heatmap":
                this.drawTrack(n,i);
                break;
            case "stranded":
                this.drawTrack(n,i);
                break;
            case "gap":
                this.drawGap(n,i);
                break;

            case "glyph":
                this.findGlyphTypes(n,i);
                if('undefined' !== typeof this.configs[n].tracks[i].hideTypes) {
                    this.maskGlyphTypes(n,i, this.configs[n].tracks[i].hideTypes)
                }
                this.drawGlyphTrack(n,i);

                break;


            default:
                // Do nothing for an unknown track type
            }
        }
    }
}


linearChromosome.prototype.drawAxis = function(n) {

    var main_cfg = this.layout;
    var main_g = this.g;
    var cfgArr = this.configs;

    var cfg = cfgArr[n].layout;
    var g = cfg.g;
    //console.log("drawing axis",cfg)

    cfg.axis_container = g.append("g")
        .attr("id", "axis_container_"+n);

     var axis = cfg.axis_container.selectAll(".axis")
        .data(d3.range(0,cfg.trackSize+1, cfg.spacing))
        .enter()
        .append("g")
        .attr("class", "axis");

    var bp2Radians = cfg.bp2Radians;

    // ===== add tick lines
    axis.append("line") // This section modified to hide spokes, show only small lines on ourer radius
        .attr("x1",function(d){var r = cfg.radius+5; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
        .attr("x2",function(d){var r = cfg.radius+10; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
        .attr("y1",function(d){var r = cfg.radius+5; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})
        .attr("y2",function(d){var r = cfg.radius+10; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})
        .attr("class", "line")
        .style("stroke", "grey")
        .style("stroke-width", "1px");

    // ===== add tick labels
    var labelData = d3.range(0,cfg.trackSize+1, cfg.spacing)
        .filter(function(v,i,arr){return i % 5 == 0})
    
    var axis_label = cfg.axis_container.selectAll(".axislabel")
    .data(labelData)
    .enter()
    .append("g")
    .attr("class", "axislabel");

    axis_label.append("text")
    .attr("class", "legend")
    .text(function(d){ var prefix = d3.formatPrefix(d);
        return prefix.scale(d) + prefix.symbol;
    })
    .style("font-family", "sans-serif")
    .style("font-size", "11px")
    .attr("text-anchor", "middle")
    .attr("dy", "1.5em")
    .attr("transform", function(d, i){return "translate(0, -10)"})
    .attr("x", function(d){var r = cfg.radius+20; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
    .attr("y", function(d){var r = cfg.radius+20; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})

    // ===== add chromosome labels
    var chrom_label = cfg.axis_container.selectAll(".chromlabel")
    .data([cfg.trackSize/2])
    .enter()
    .append("g")
    .attr("class", "chromlabel");

    chrom_label.append("text")
    .attr("class", "legend")
    .text(cfg.labels[0])
    .style("font-family", "sans-serif")
    .style("font-size", "14px")
    .attr("text-anchor", "middle")
    .attr("dy", "1.5em")
    .style("font-weight","bold")
    .attr("transform", function(d, i){return "translate(0, -10)"})
    .attr("x", function(d){var r = cfg.radius+45; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
    .attr("y", function(d){var r = cfg.radius+45; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})


    // ===== add axis line arcs
    var outerAxis = cfg.axis_container.selectAll(".outerAxis")
        .data([cfg])
        .enter()
        .append("g")
        .attr("class", "outerAxis");

    var arcConfig = {'startAngle':cfg.startAngle,'endAngle':cfg.endAngle}
    var arc = d3.svg.arc()
        .innerRadius(cfg.radius+5)
        .outerRadius(cfg.radius+5)

    outerAxis.append("path")
        .style("fill", "none")
        .style("stroke", 'grey')
        .attr("class", "outerAxis")
        .attr("d",function(d){return arc(d)})
        .attr("transform","translate("+cfg.w2+","+cfg.h2+")")
}


linearChromosome.prototype.moveAxis = function(n){
    //console.log("moving",n)
    var main_cfg = this.layout;
    var main_g = this.g;
    var cfgArr = this.configs;

    var cfg = cfgArr[n].layout;
    var g = cfg.g;
    //console.log("drawing axis",cfg)

    var axis_container = cfg.axis_container; 
    var axis = axis_container.selectAll("g.axis")
    var bp2Radians = cfg.bp2Radians;

    // ===== move tick lines
    axis.selectAll("line") // This section modified to hide spokes, show only small lines on ourer radius
        .transition()
        .duration(1000)
        .attr("x1",function(d){var r = cfg.radius+5; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
        .attr("x2",function(d){var r = cfg.radius+10; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
        .attr("y1",function(d){var r = cfg.radius+5; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})
        .attr("y2",function(d){var r = cfg.radius+10; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})


    // ===== move tick labels
    var labelData = d3.range(0,cfg.trackSize+1, cfg.spacing)
        .filter(function(v,i,arr){return i % 5 == 0})
    
    var axis_label = axis_container.selectAll(".axislabel")
        .selectAll("text.legend")
        .transition()
        .duration(1000)
        .attr("transform", function(d, i){return "translate(0, -10)"})
        .attr("x", function(d){var r = cfg.radius+20; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
        .attr("y", function(d){var r = cfg.radius+20; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})

    // ===== move chromosome labels
    var chrom_label = cfg.axis_container.select("g.chromlabel")
        .selectAll("text.legend")
        .transition()
        .duration(1000)
        .attr("transform", function(d, i){return "translate(0, -10)"})
        .attr("x", function(d){var r = cfg.radius+45; var theta = bp2Radians(d); return cfg.w2 + (r*Math.cos(theta-cfg.PI2))})
        .attr("y", function(d){var r = cfg.radius+45; var theta = bp2Radians(d); return cfg.h2 + (r*Math.sin(theta-cfg.PI2))})


    // ===== move axis line arcs
    var arc = d3.svg.arc()
        .innerRadius(cfg.radius+5)
        .outerRadius(cfg.radius+5)

    var outerAxis = cfg.axis_container.select(".outerAxis")
        .selectAll("path")
        .transition()
        .duration(1000)
        .attr("d",function(d){return arc(d)})
        .attr("transform","translate("+cfg.w2+","+cfg.h2+")")

}

////////////////////////////////////////////////
//
// Track type tracks (as blocks without strands)
//
////////////////////////////////////////////////

linearChromosome.prototype.drawTrack = function(n, i, animate) {
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("stranded track",cfg)
    var main_g = this.g;
    var g = main_g.select("#chr_"+n+"-"+track.trackName)
    if(!g.node()){
        var g = cfg.g.append("g")
            .attr("id","chr_"+n+"-"+track.trackName)
            .attr("class","chr" + n + " " + track.trackName);        
    }

    // scale the track radius to the plot size
    if('undefined' == typeof track.inner_radius_percent) {
        track.inner_radius_percent = d3.min([100,track.inner_radius]); 
    }
    track.inner_radius = cfg.radius/100 * track.inner_radius_percent; 

    if('undefined' == typeof track.outer_radius_percent) {
        track.outer_radius_percent = d3.min([100,track.outer_radius]); 
    }
    track.outer_radius = cfg.radius/100 * track.outer_radius_percent; 


    // The arc object which will be passed in to each
    // set of data
    var arc = d3.svg.arc()
        .innerRadius(function(d){ return (('undefined' == typeof animate) ? 
                      calcInnerRadius(track.inner_radius, track.outer_radius, d.strand) 
                      : 1);})
        .outerRadius(function(d){ return (('undefined' == typeof animate) ? 
                      calcOuterRadius(track.inner_radius, track.outer_radius, d.strand)
                      : 2);})
        .startAngle(function(d){
            if(track.min_slice && (d.end - d.start) < cfg.min_bp_per_slice) {
                return cfg.startAngle + (d.start - ((d.end - d.start - cfg.min_bp_per_slice_half) / 2))*cfg.radians_pre_bp;
            } else {
                return cfg.startAngle + cfg.radians_pre_bp*d.start;
            }
        })
        .endAngle(function(d){
            if(track.min_slice && (d.end - d.start) < cfg.min_bp_per_slice) {
                return cfg.startAngle + (d.end + ((d.end - d.start - cfg.min_bp_per_slice_half)/2))*cfg.radians_pre_bp;
            } else {
                return cfg.startAngle + cfg.radians_pre_bp*d.end;
            }
        });

    // Draw the track, putting in elements such as hover colour change
    // if one exists, click events, etc
    var paths = g.selectAll(".tracks."+track.trackName)
    .data(track.items)
    .enter()
    .append("path")

    paths.attr("d", arc)
        .attr("class", function(d) { return track.trackName + ('undefined' !== typeof d.strand ? '_' + (d.strand == 1 ? 'pos' : 'neg') : '') + ' ' + ('undefined' !== typeof d.extraclass ? d.extraclass : '') })
        .attr("transform", "translate("+cfg.w2+","+cfg.h2+")")
        .on("click", function(d,i) {
            if('undefined' !== typeof track.mouseclick) {
                var fn = window[track.mouseclick];
                if('object' ==  typeof fn) {
                    return fn.onclick(track.trackName, d, cfg.plotid);
                } else if('function' == typeof fn) {
                    return fn(track.trackName, d, cfg.plotid);
                }
            } else {null;}
        })
        .on("mouseover", function(d, i) {
            //tip.show(d);
            //console.log(this)
            //morf.setGeneTooltip(this,d.oid);
            if('undefined' !== typeof track.mouseover_callback) {
                var fn = window[track.mouseover_callback];
                if('object' ==  typeof fn) {
                    fn.mouseover(track.trackName, d, cfg.plotid);
                    return true;
                } else if('function' == typeof fn) {
                    return fn(track.trackNamed, cfg.plotid);
                }
            } else {
                return null;
            }
        })
        .on("mouseout", function(d, i){
            //tip.hide(d);
            if('undefined' !== typeof track.mouseout_callback) {
                var fn = window[track.mouseout_callback];
                if('object' ==  typeof fn) {
                    return fn.mouseout(track.trackName, d, cfg.plotid);
                } else if('function' == typeof fn) {
                    return fn(track.trackNamed, cfg.plotid);
                }
            } else {
                return null;
            }
        });

    //===== add heatmap tracktype actions
    if(track.trackType=='heatmap'){

        // create colour scale
        var palette = track.palette;
        var heatmapColour = d3.scale.linear()
            .domain(d3.range(0, 1, 1.0 / (palette.length - 1)))
            .range(palette);

        // scale data between 0-1
        var value_elements = track.items.map(function( item ) { return item.value; } );
        var pos_vals = track.items.map(function(item){return Math.abs(item.value);})
        value_elements = [0-d3.max(pos_vals),d3.max(pos_vals)]
        var dataToUnitScale = d3.scale.linear()
            .domain(d3.extent(value_elements))
            .range([0,1]);

        // filter items with a value.. these are heatmap elements.. 
        paths.filter(function(d){
            return d.value != 'undefined'
        }).attr('fill', function(d) { return heatmapColour(dataToUnitScale(d.value));})
    }

    // If we're doing an animated addition, move the track out to its
    // new spot
    if('undefined' !== typeof animate) {
        this.moveTrack(n, i, track.inner_radius, track.outer_radius);
    }

    // And check if we've been asked to do a centre line
    //if('undefined' !== typeof track.centre_line_stroke) {
    //    this.drawCircle(track.trackName, (track.inner_radius + track.outer_radius)/2, track.centre_line_stroke, animate);
    //}

    this.configs[n].tracks[i].visible = true;

    // check if there is a legend to add
    if(track.showLegend){
        // check if its already been added
        var legendContainer = d3.select(this.layout.container+'_legend');
        var groupId = track.trackName + '-legend';
        var legend = legendContainer.select("#"+groupId)
        if(!legend.node()){
             this.addLegend(i);
        }

    }
}

linearChromosome.prototype.moveTrack = function(n,i,innerRadius,outerRadius){
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    var main_g = this.g;
    var g = main_g.select("#chr_"+n+"-"+track.trackName)
    
    // scale the track radius to the plot size
    if('undefined' == typeof track.inner_radius_percent) {
        track.inner_radius_percent = d3.min([100,track.inner_radius]); 
    }
    track.inner_radius = cfg.radius/100 * track.inner_radius_percent; 

    if('undefined' == typeof track.outer_radius_percent) {
        track.outer_radius_percent = d3.min([100,track.outer_radius]); 
    }
    track.outer_radius = cfg.radius/100 * track.outer_radius_percent; 


    // We needed to save the new radius but if this
    // track isn't visible, do nothing
    if(! track.visible) {
    return;
    }
    
    var arcShrink = d3.svg.arc()
    .innerRadius(function(d){return calcInnerRadius(innerRadius, outerRadius, d.strand);})
    .outerRadius(function(d){return calcOuterRadius(innerRadius, outerRadius, d.strand);})
        .startAngle(function(d){
            if(track.min_slice && (d.end - d.start) < cfg.min_bp_per_slice) {
                return cfg.startAngle + (d.start - ((d.end - d.start - cfg.min_bp_per_slice_half) / 2))*cfg.radians_pre_bp;
            } else {
                return cfg.startAngle + cfg.radians_pre_bp*d.start;
            }
        })
        .endAngle(function(d){
            if(track.min_slice && (d.end - d.start) < cfg.min_bp_per_slice) {
                return cfg.startAngle + (d.end + ((d.end - d.start - cfg.min_bp_per_slice_half)/2))*cfg.radians_pre_bp;
            } else {
                return cfg.startAngle + cfg.radians_pre_bp*d.end;
            }
    });
    
    var paths = g.selectAll("path")
        paths.transition()
        .duration(1000)
        .attr("d", arcShrink)
        .attr("transform", "translate("+cfg.w2+","+cfg.h2+")")
}


linearChromosome.prototype.removeTrack = function(n,i){
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("stranded track",cfg)
    var main_g = this.g;
    var g = cfg.g.select("#chr_"+n+"-"+track.trackName) // chromosome group

    // track isn't visible, do nothing
    if(! track.visible) {
    return;
    }
    
    var arcShrink = d3.svg.arc()
    .innerRadius(1)
    .outerRadius(2)
    .startAngle(function(d){if(track.min_slice && (d.end - d.start) < cfg.min_bp_per_slice) {
        return (d.start - ((d.end - d.start - cfg.min_bp_per_slice_half) / 2))*cfg.radians_pre_bp;
        } else {
        return cfg.radians_pre_bp*d.start;
        }
    })
    .endAngle(function(d){if(track.min_slice && (d.end - d.start) < cfg.min_bp_per_slice) {
        return (d.end + ((d.end - d.start - cfg.min_bp_per_slice_half)/2))*cfg.radians_pre_bp;
        } else {
        return cfg.radians_pre_bp*d.end;
        }
    });
    
    
    var paths = g.selectAll("path")
    
    paths.transition()
        .duration(1000)
        .attr("d", arcShrink)
        .style("opacity", 0)
        .remove();

    //if('undefined' !== track.centre_line_stroke) {
    //    this.removeCircle(track.trackName);
    // }

    this.configs[n].tracks[i].visible = false;

    // assuming track is being removed for all chromosomes..
    this.removeLegend(i)
}

linearChromosome.prototype.addLegend = function(i){
    
    var cfg = this.layout;
    var svg = this.container;

    var tracks = this.configs.map(function(cfg){
        return cfg.tracks[i]
    })

    // find which region types are actually present making sure not to select duplicates
    var regions = tracks.map(function(t){
        return t.items;
    }).flatten().map(function(item){
        return item.name;
    }).distinct().sort(function(a,b){
        var a = a.toUpperCase();
        var b = b.toUpperCase();
        return (a<b)?-1:(a>b)?1:0;
    });// sort the list so it appears in a sensible (and consistent) order

    // merge legends, make sure they are all the same
    var trackLegend = tracks.map(function(t){return t.legend})
        .filter(Boolean)
        .reduce(function (r, o) {
            Object.keys(o).forEach(function(k){
                r[k] = o[k];
            });
            return r;
        }, {});

    // make a legend container if it doesnt exist
    var container = d3.select(cfg.container)
    var legendContainer = container.select(cfg.container+'_legend')
   
    // get the sizing ** NB must be the same values in removeLegend()
    var width = parseFloat(legendContainer.node()?legendContainer.attr("width"):svg.attr("width"))
    var lengths = regions.map(function(r){
        return r.length;
    })
    var maxlen = d3.max(lengths)
    var rect_size = 12;
    var padding = 5
    var item_width = maxlen * 8 + rect_size + padding;
    var num_per_row = parseInt(width / item_width) 
    var num_rows = parseInt(regions.length/num_per_row) + 1;
    var row_height = rect_size + padding;
    var legend_height = row_height * (num_rows + 1)


    if(!legendContainer.node()){
        var legendContainer = container.append('svg')
            .attr("id",cfg.containerid+'_legend')
            .attr("width",width)
            .attr("height",legend_height)
    } else {
        // if it already exists, we need to adjust the height    
        legendContainer.attr("height",parseFloat(legendContainer.attr("height"))+legend_height)
    }

    // select or make a group for the track
    var groupId = tracks[0].trackName + '-legend';
    var legend = legendContainer.select("#"+groupId)
    if(!legend.node()){
        var legend = legendContainer.append("g")
            .attr("id",groupId)
    }
    legend.selectAll("*").remove();

    // add the title
    var xMid = parseFloat(legendContainer.attr("width"))/2
    legend.append("g").attr("id",groupId + '-title')
        .append("text")
        .text(tracks[0].trackLabel + ' legend')
        .attr("x",xMid)
        .attr("y",(row_height/2) + padding)
        //.attr("alignment-baseline","middle")
        .style("text-anchor","middle")
        .style("font-weight","bold")

    // add data groups
    var items = legend.append("g").attr("id",groupId + '-items')
        .selectAll("g")
        .data(regions)
        .enter()
        .append("g")
        .attr("class",function(d){return 'legend-key-'+trackLegend[d]})
   
    // add filled rects        
    var rects = items.append("rect")
        //.attr("x",function(d,i){return (space_per_item*size)/2 + (i%num_per_row)*space_per_item*size})
        //.attr("y",function(d,i){return 0 + (Math.floor(i/num_per_row) + 1)*(size + vertical_spacing)})
        .attr("x",function(d,i){return (i%num_per_row)*item_width})
        .attr("y",function(d,i){return (parseInt(i/num_per_row)+1)*row_height})
        .attr("width",rect_size)
        .attr("height",rect_size)
        .attr("class",function(d){ 
            return 'legend-key-'+trackLegend[d];
        })
      
    // add text labels
    var text = items.append("text")
        .text(function(d){return d})
        .attr("x",function(d,i){return (i%num_per_row)*item_width})
        .attr("y",function(d,i){return (parseInt(i/num_per_row)+1)*row_height})
        .attr("alignment-baseline","middle")
        .attr("transform","translate("+(rect_size+4)+","+(row_height/2)+")")
        .style("fill","#000")
        .style("stroke","none")


    // center the item group
    var item_g = legend.select('#'+groupId+'-items')
    var items_width = item_g.node().getBBox().width
    item_g.attr("transform","translate("+(width - items_width)/2+",0)")


    // add mouseover highlight functions
    items.on("mouseover",function(d){
        var to_select = d3.select(this).attr("class")
        var group = d3.selectAll(cfg.container).selectAll("g."+tracks[0].trackName)
        group.selectAll("path").style("opacity",0.3)
        var selected = group.selectAll("path."+to_select)
            .style("opacity",1)
    }).on("mouseout",function(d){
        var to_select = d3.select(this).attr("class")
        var group = d3.selectAll(cfg.container).selectAll("g."+tracks[0].trackName)
            .selectAll("path")
            .style("opacity",1)
    })
}

linearChromosome.prototype.removeLegend = function(i){
    
    var cfg = this.layout;
    var svg = this.container;

    var tracks = this.configs.map(function(cfg){
        return cfg.tracks[i]
    })

    // find which region types are actually present making sure not to select duplicates
    var regions = tracks.map(function(t){
        return t.items;
    }).flatten().map(function(item){
        return item.name;
    }).distinct().sort(function(a,b){
        var a = a.toUpperCase();
        var b = b.toUpperCase();
        return (a<b)?-1:(a>b)?1:0;
    });// sort the list so it appears in a sensible (and consistent) order


    // get the sizing
    var width = parseFloat(svg.attr("width"))
    var lengths = regions.map(function(r){
        return r.length;
    })
    var maxlen = d3.max(lengths)
    var rect_size = 12;
    var padding = 5
    var item_width = maxlen * 8 + rect_size + padding;
    var num_per_row = parseInt(width / item_width) 
    var num_rows = parseInt(regions.length/num_per_row) + 1;
    var row_height = rect_size + padding;
    var legend_height = row_height * (num_rows + 1)
    
    // grab the legend container
    var container = d3.select(cfg.container)
    var legendContainer = container.select(cfg.container+'_legend')
   
    // remove the group
    var groupId = tracks[0].trackName + '-legend';
    var legend = legendContainer.select("#"+groupId)
    if(legend.node()){
        legend.remove();
        // if we removed a group we need to reduce the height of the container    
        legendContainer.attr("height",parseFloat(legendContainer.attr("height"))-legend_height)
    }
}

/////////////////////////////////////////
//
// Plot type tracks (as in line graphs)
//
/////////////////////////////////////////

linearChromosome.prototype.drawPlot = function(n,i, animate) {

    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("plot track",cfg, track)
    var main_g = this.g;
    var g = cfg.g.select("#chr_"+n+"-"+track.trackName)
    if(!g.node()){
        var g = cfg.g.append("g")
            .attr("id","chr_"+n+"-"+track.trackName)
            .attr("class","chr" + n + " " + track.trackName);
    }
    // scale the track radius to the plot size
    if('undefined' == typeof track.plot_radius_percent) {
        track.plot_radius_percent = d3.min([100,track.plot_radius]); 
    }
    track.plot_radius = cfg.radius/100 * track.plot_radius_percent; 

    if('undefined' == typeof track.plot_width_percent) {
        track.plot_width_percent = d3.min([100,track.plot_width]); 
    }
    track.plot_width = cfg.radius/100 * track.plot_width_percent; 

    //
    this.configs[n].tracks[i].plotRange = d3.scale.linear()
    .domain([track.plot_min, track.plot_max])
    .range([track.plot_radius-(track.plot_width/2), track.plot_radius+(track.plot_width/2)]);

    var plotRange = this.configs[n].tracks[i].plotRange;
    var bp2Radians = cfg.bp2Radians

    var lineFunction = d3.svg.line()
        .x(function(d,i){
            var r = ('undefined'==typeof animate)?plotRange(d):1;
            var theta = bp2Radians(i*track.bp_per_element);
            return cfg.w2+r*Math.cos(theta-cfg.PI2)
        })
        .y(function(d,i){ 
            var r = ('undefined'==typeof animate)?plotRange(d):1;
            var theta = bp2Radians(i*track.bp_per_element);
            return cfg.h2+r*Math.sin(theta-cfg.PI2)
        })
        .interpolate("linear");

    g.append("path")
        .attr("d", lineFunction(track.items))
        .attr("class", track.trackName)
        .attr("id", track.trackName)
        .attr("stroke-width", 1)
        .attr("stroke","black")
        .attr("fill", "none");

    // now add an arc to show the mean
    if('undefined' !== typeof track.plot_mean) {
        
        var arcConfig = {'startAngle':cfg.startAngle,'endAngle':cfg.endAngle}
        var arc = d3.svg.arc()
            .innerRadius(plotRange(track.plot_mean))
            .outerRadius(plotRange(track.plot_mean))

        g.append("path")
            .style("fill", "none")
            .style("stroke", 'grey')
            .attr("class",track.trackName + "_arc")
            .attr("d", arc(arcConfig))
            .attr("transform","translate("+cfg.w2+","+cfg.h2+")")

    } 

        // And if we're doing an animated entrance...
    if('undefined' !== typeof animate) {
        this.movePlot(n,i, track.plot_radius);
    }
}

linearChromosome.prototype.movePlot = function(n,i, radius) {
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("plot track",cfg, track)
    var main_g = this.g;
    var g = main_g.select("#chr_"+n+"-"+track.trackName)

    // scale the track radius to the plot size
    if('undefined' == typeof track.plot_radius_percent) {
        track.plot_radius_percent = d3.min([100,track.plot_radius]); 
    }
    track.plot_radius = cfg.radius/100 * track.plot_radius_percent; 

    if('undefined' == typeof track.plot_width_percent) {
        track.plot_width_percent = d3.min([100,track.plot_width]); 
    }
    track.plot_width = cfg.radius/100 * track.plot_width_percent; 

    //
    this.configs[n].tracks[i].plotRange = d3.scale.linear()
    .domain([track.plot_min, track.plot_max])
    .range([track.plot_radius-(track.plot_width/2), track.plot_radius+(track.plot_width/2)]);


    var plotRange = this.configs[n].tracks[i].plotRange;
    var bp2Radians = cfg.bp2Radians

    var lineFunction = d3.svg.line()
        .x(function(d,i){
            var r = ('undefined'==typeof animate)?plotRange(d):1;
            var theta = bp2Radians(i*track.bp_per_element);
            return cfg.w2+r*Math.cos(theta-cfg.PI2)
        })
        .y(function(d,i){ 
            var r = ('undefined'==typeof animate)?plotRange(d):1;
            var theta = bp2Radians(i*track.bp_per_element);
            return cfg.h2+r*Math.sin(theta-cfg.PI2)
        })
        .interpolate("linear");

    var plot = g.selectAll("." + track.trackName)

    plot.transition()
    .duration(1000)
    .attr("d", function(d,i) { return lineFunction(track.items)});

    // Now move the mean arc if we have one
    if('undefined' !== typeof track.plot_mean) {
        
        var arcConfig = {'startAngle':cfg.startAngle,'endAngle':cfg.endAngle}
        var arc = d3.svg.arc()
            .innerRadius(plotRange(track.plot_mean))
            .outerRadius(plotRange(track.plot_mean))

        g.selectAll("path."+track.trackName + "_arc")
            .style("opacity", 0)
            .transition()
            .duration(1000)
            .style("opacity", 1)
            .attr("d", arc(arcConfig))
            .attr("transform","translate("+cfg.w2+","+cfg.h2+")")
            

    } 
}

linearChromosome.prototype.removePlot = function(n,i) {
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("plot track",cfg, track)
    var main_g = this.g;
    var g = main_g.select("#chr_"+n+"-"+track.trackName)

    var plotRange = this.configs[n].tracks[i].plotRange;
    var bp2Radians = cfg.bp2Radians


    var lineFunction = d3.svg.line()
        .x(function(d,i){
            var r = 1;
            var theta = bp2Radians(i*track.bp_per_element);
            return cfg.w2+r*Math.cos(theta-cfg.PI2)
        })
        .y(function(d,i){ 
            var r = 1;
            var theta = bp2Radians(i*track.bp_per_element);
            return cfg.h2+r*Math.sin(theta-cfg.PI2)
        })
        .interpolate("linear");


    // remove the mean arc
    g.selectAll("path."+track.trackName + "_arc").remove()
    
    g.selectAll("." + track.trackName)
    .transition()
    .duration(1000)
    .attr("d", lineFunction(track.items))
    .style("opacity", 0)
    .remove();

    // Mark the track as not visible
    this.configs[n].tracks[i].visible = false;
}


/////////////////////////////////////////
//
// Plot area plot tracks 
//
/////////////////////////////////////////



linearChromosome.prototype.drawAreaPlot = function(n,i,animate){
    
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("plot track",cfg, track)
    var main_g = this.g;
    var g = cfg.g.select("#chr_"+n+"-"+track.trackName)
    if(!g.node()){
        var g = cfg.g.append("g")
            .attr("id","chr_"+n+"-"+track.trackName)
            .attr("class","chr" + n + " " + track.trackName);
    }

    // scale the track radius to the plot size
    if('undefined' == typeof track.plot_radius_percent) {
        track.plot_radius_percent = d3.min([100,track.plot_radius]); 
    }
    track.plot_radius = cfg.radius/100 * track.plot_radius_percent; 

    if('undefined' == typeof track.plot_width_percent) {
        track.plot_width_percent = d3.min([100,track.plot_width]); 
    }
    track.plot_width = cfg.radius/100 * track.plot_width_percent; 

    //
    this.configs[n].tracks[i].plotRange = d3.scale.linear()
    .domain([track.plot_min, track.plot_max])
    .range([track.plot_radius-(track.plot_width/2), track.plot_radius+(track.plot_width/2)]);

    var plotRange = this.configs[n].tracks[i].plotRange;
    var bp2Radians = cfg.bp2Radians


    g.datum(track.items)

    // area function 
    var areaAbove = d3.svg.area()
        .interpolate("linear")
        .x0(function(d,i){
            var r = ('undefined' == typeof animate) ? plotRange(track.plot_mean) : 1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.w2 + r*Math.cos(theta-cfg.PI2)
        })
        .y0(function(d,i){
            var r = ('undefined' == typeof animate) ? plotRange(track.plot_mean) : 1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.h2 + r*Math.sin(theta-cfg.PI2)
        })
        .x1(function(d,i){
            var r = ('undefined' == typeof animate) ? plotRange(d):1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.w2 + r*Math.cos(theta-cfg.PI2)
        })
        .y1(function(d,i){
            var r = ('undefined' == typeof animate) ? plotRange(d):1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.h2 + r*Math.sin(theta-cfg.PI2)
        })

    //g.append("clipPath")
    //    .attr("id", track.trackName+"-clip-above")
    //    .append("path")
    //    .attr("class",track.trackName)
    //    .attr("d",areaAbove);

    g.append("path")
        .attr("class", track.trackName)
        .attr("clip-path", "url(#"+track.trackName+"-clip-above)")
        .attr("d", function(d){return areaAbove(d)})
        .style("fill","black")

    // And if we're doing an animated entrance...
    if('undefined' !== typeof animate) {
        //console.log(track.plot_radius)
        this.moveAreaPlot(n,i, track.plot_radius);
    } 
}


linearChromosome.prototype.moveAreaPlot = function(n,i,radius){

    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("plot track",cfg, track)
    var main_g = this.g;
    var g = cfg.g.select("#chr_"+n+"-"+track.trackName)

    // Save this in case this is a change of radius
    // ratherthan an animated entrance
    if('undefined' !== typeof this.configs[n].tracks[i].plot_radius) {
        this.configs[n].tracks[i].plot_radius = radius;
    }

    // We needed to save the new radius but if this
    // track isn't visible, do nothing
    if(! this.configs[n].tracks[i].visible) {
        return;
    }

    this.configs[n].tracks[i].plotRange = d3.scale.linear()
    .domain([track.plot_min, track.plot_max])
    .range([track.plot_radius-(track.plot_width/2), track.plot_radius+(track.plot_width/2)]);

    var plotRange = this.configs[n].tracks[i].plotRange;
    var bp2Radians = cfg.bp2Radians

    //g.datum(track.items)

    // area function 
    var areaAbove = d3.svg.area()
        .interpolate("linear")
        .x0(function(d,i){
            var r = plotRange(track.plot_mean);
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.w2 + r*Math.cos(theta-cfg.PI2)
        })
        .y0(function(d,i){
            var r = plotRange(track.plot_mean) ;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.h2 + r*Math.sin(theta-cfg.PI2)
        })
        .x1(function(d,i){
            var r = plotRange(d);
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.w2 + r*Math.cos(theta-cfg.PI2)
        })
        .y1(function(d,i){
            var r = plotRange(d);
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.h2 + r*Math.sin(theta-cfg.PI2)
        })

    g.selectAll("path." + track.trackName)
        //.attr("clip-path", "url(#"+track.trackName+"-clip-above)")
        .transition()
        .duration(1000)
        .attr("d", function(d){return areaAbove(d)})

}


linearChromosome.prototype.removeAreaPlot = function(n,i){
 
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("plot track",cfg, track)
    var main_g = this.g;
    var g = main_g.select("#chr_"+n+"-"+track.trackName)


    var plotRange = this.configs[n].tracks[i].plotRange;
    var bp2Radians = cfg.bp2Radians

    // area function 
    var areaAbove = d3.svg.area()
        .interpolate("linear")
        .x0(function(d,i){
            var r = 1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.w2 + r*Math.cos(theta-cfg.PI2)
        })
        .y0(function(d,i){
            var r = 1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.h2 + r*Math.sin(theta-cfg.PI2)
        })
        .x1(function(d,i){
            var r = 1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.w2 + r*Math.cos(theta-cfg.PI2)
        })
        .y1(function(d,i){
            var r = 1;
            var theta = bp2Radians(i * track.bp_per_element);
            return cfg.h2 + r*Math.sin(theta-cfg.PI2)
        })
    
    g.selectAll("path." + track.trackName)
        .transition()
        .duration(1000)
        .attr("d", function(d,i) {return areaAbove(d)})
        .style("opacity", 0)
        .remove();
    
    this.configs[n].tracks[i].visible = false;
}



////////////////////////////////////////////////
//
// Gap type tracks
//
////////////////////////////////////////////////


linearChromosome.prototype.drawGap = function(n,i,animate){

    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]
    var main_g = this.g;
    var g = cfg.g.append("g")
        .attr("id","chr_"+n+"-"+track.trackName)
        .attr("class","chr" + n + " " + track.trackName);
  
    // scale the track radius to the plot size
    if('undefined' == typeof track.inner_radius_percent) {
        track.inner_radius_percent = d3.min([100,track.inner_radius]); 
    }
    track.inner_radius = cfg.radius/100 * track.inner_radius_percent; 

    if('undefined' == typeof track.outer_radius_percent) {
        track.outer_radius_percent = d3.min([100,track.outer_radius]); 
    }
    track.outer_radius = cfg.radius/100 * track.outer_radius_percent; 

    var jaggedLine = this.jaggedLineGenerator    
    var gap_range = ('undefined' == typeof animate) ? d3.range(track.inner_radius, track.outer_radius, 8) : [1,2];
    var gaps = g.selectAll(".tracks."+track.trackName)
        .data(track.items)
        .enter()
        .append("g")
        .attr("class", function(d) { return track.trackName + ' ' + track.trackName + '_g ' + track.trackName + '_' + d.name + ' ' + ('undefined' !== typeof d.extraclass ? d.extraclass : '') })
        .attr("transform", "translate("+cfg.w2+","+cfg.h2+")")
        .each(function(d) {
            d3.select(this)
            .append("path")
            .attr("d", jaggedLine(cfg,d.start, gap_range))
            .attr("class", function(d2) { return track.trackName + ' ' + track.trackName + '_line' + ('undefined' !== typeof d.extraclass ? d.extraclass : '') })
            .attr("stroke-width", 1)
            .attr("fill", "none");

            d3.select(this)
            .append("path")
            .attr("d", jaggedLine(cfg,d.end, gap_range))
            .attr("class", function(d2) { return track.trackName + ' ' + track.trackName + '_line' + ('undefined' !== typeof d.extraclass ? d.extraclass : '') })
            .attr("stroke-width", 1)
            .attr("fill", "none");
        });
}


linearChromosome.prototype.jaggedLineGenerator = function(cfg, bp, data) {
    var bp2Radians = cfg.bp2Radians;
    var generator = d3.svg.line()
        .x(function(d,i){
            var offset = ((i % 2 === 0) ? 0.02 : -0.02); 
            var theta = bp2Radians(bp) 
            return d * Math.cos(theta-cfg.PI2+(i?offset:0))
        })
        .y(function(d,i){
            var offset = ((i % 2 === 0) ? 0.02 : -0.02); 
            var theta = bp2Radians(bp) 
            return d * Math.sin(theta-cfg.PI2+(i?offset:0)); 
        })
        .interpolate("linear");
    return generator(data);
}



////////////////////////////////////////////////
//
// Glyph type tracks
//
////////////////////////////////////////////////

linearChromosome.prototype.drawGlyphTrack = function(n,i) {
    
    var cfg = this.configs[n].layout
    var track = this.configs[n].tracks[i]

    //console.log("glyph track",cfg, track)
    var g = cfg.g.append("g")
        .attr("id","chr_"+n+"-"+track.trackName)
        .attr("class","chr" + n + " " + track.trackName);
    var stack_count = 0;
    var items = track.items.filter(function(d) { return track.visTypes.contains(d.type) } );

   // scale the track radius to the plot size
    if('undefined' == typeof track.radius_percent) {
        track.radius_percent = d3.min([100,track.radius]); 
    }
    track.radius = cfg.radius/100 * track.radius_percent; 

    // Because on update the order of processing changes we need
    // to recompute the stacking order manually each time
    for(var i = 0; i < items.length; i++) {
        if(i < 1) {
            items[i].stackCount = 0;
            continue;
        }

        var bp2Radians = cfg.bp2Radians;
        var theta_this = bp2Radians(items[i].bp)
        var theta_last = bp2Radians(items[i-1].bp)
        var r = track.radius;
        var xs=(cfg.h2 + (r*Math.sin(theta_this-cfg.PI2)))-(cfg.h2 + (r*Math.sin(theta_last-cfg.PI2)));
        var ys=(cfg.w2 + (r*Math.cos(theta_this-cfg.PI2)))-(cfg.w2 + (r*Math.cos(theta_last-cfg.PI2)));
            
        xs = xs * xs;
        ys = ys * ys;

        var dist = Math.sqrt(xs + ys);
        if(dist < track.pixel_spacing) { 
            items[i].stackCount = items[i-1].stackCount + 1; 
            continue;
        }

        items[i].stackCount = 0;
    }

    var x = function(d,i){
        var r = ((track.glyph_buffer * d.stackCount) + track.radius);
        var theta = bp2Radians(d.bp)
        return cfg.w2 + r*Math.cos((theta-cfg.PI2));
    };
    var y = function(d,i){
        var r = ((track.glyph_buffer * d.stackCount) + track.radius);
        var theta = bp2Radians(d.bp)
        return cfg.h2 + r*Math.sin((theta-cfg.PI2));
    };

    var trackPath = g.selectAll("." + track.trackName)
        //    var trackPath = track.container.selectAll("." + track.trackName)
        .data(items, function(d) { return d.id; });

    trackPath.transition()
        .duration(1000)
        .attr("transform", function(d,i) { return "translate(" + x(d,i) + ","
            + y(d,i) + ")" })
        .style("opacity", 1);    

    trackPath.exit()
        .transition()
        .duration(1000)
        .attr("transform", "translate(" + cfg.h2 + "," + cfg.w2 + ")")
        .style("opacity", 0)
        .remove();

    trackPath.enter()
        .append('path')
        .attr('id', function(d,i) { return track.trackName + "_glyph" + d.id; })
        .attr('class', function(d) {return track.trackName + '_' + d.type + ' ' + track.trackName})
        .attr("d", d3.svg.symbol().type(track.glyphType).size(track.glyphSize))
        .attr("transform", "translate(" + cfg.h2 + "," + cfg.w2 + ")")
        .style("opacity", 0)
        .transition()
        .duration(1000)
        .attr("transform", function(d,i) { 
            return "translate("+x(d,i)+","+y(d,i)+")"
        })
        .style("opacity", 1);
}





////////////////////////////////////////////////
//
// Brush functionality
//
////////////////////////////////////////////////

linearChromosome.prototype.attachBrush = function(callbackObj) {
    if('undefined' !== typeof this.callbackObj) {
        if( Object.prototype.toString.call( callbackObj ) === '[object Array]' ) { 
            this.callbackObj.push(callbackObj);
        } else {
            var tmpobj = this.callbackObj;
            this.callbackObj = [tmpobj, callbackObj];
        }
    } else {
        this.callbackObj = callbackObj;
        this.createBrush();
    }

}

linearChromosome.prototype.redrawBrush = function(n, startRad, endRad) {
    var cfg = this.configs[n].layout;

    if('undefined' !== typeof this.brush) {

    this.brushArc
        .outerRadius(cfg.radius);

    this.brush
        .transition()
        .duration(1000)
        .attr("transform", "translate("+cfg.w2+","+cfg.h2+")");

    this.moveBrush(startRad, endRad);

    d3.select("#brushStart_" + cfg.containerid)     
        .transition()
        .duration(1000)
        .attr("cx", cfg.h/2 + ((cfg.radius)*Math.cos(startRad-cfg.PI2)))
        .attr("cy", cfg.h/2 + ((cfg.radius)*Math.sin(startRad-cfg.PI2)));

    d3.select("#brushEnd_" + cfg.containerid)       
        .transition()
        .duration(1000)
        .attr("cx", cfg.w2 + ((cfg.radius)*Math.cos(endRad-cfg.PI2)))
        .attr("cy", cfg.h2 + ((cfg.radius)*Math.sin(endRad-cfg.PI2)));

    }
}


linearChromosome.prototype.createBrush = function() {
    //console.log("creating brush")
    var g = this.g.append("g").attr("id","brush_g");
    var cfg = this.layout;
    var self = this;


    this.brushStart = 0;
    this.brushEnd = 0;
    this.brushStartBP = 0;
    this.brushEndBP = 0;
    this.brushN = 0;
    this.brushStartRad = function(){
        var n = this.brushN;
        var cfg = this.configs[n].layout;
        var scale = cfg.bp2Radians
        return scale(this.brushStartBP);
    }

    this.brushEndRad = function(){
        var n = this.brushN;
        var cfg = this.configs[n].layout;
        var scale = cfg.bp2Radians
        return scale(this.brushEndBP);
    }

    this.brushArc = d3.svg.arc()
        .innerRadius(20)
        .outerRadius(this.layout.radius)
        .startAngle(function(d){return self.brushStartRad()})
        .endAngle(function(d){return self.brushEndRad()})

    this.brush = g.insert("path", "defs")
        .attr("d", this.brushArc)
        .attr("id", "polarbrush_" + cfg.containerid)
        .attr("class", "polarbrush circularbrush")
        .attr("transform", "translate("+cfg.w2+","+cfg.h2+")")

    // add drag function
    var dragStart = d3.behavior.drag()
        .on("drag", function(d) {
            var mx = d3.mouse(this)[0] - self.layout.w2;
            var my = d3.mouse(this)[1] - self.layout.h2;
            var pos = self.posFromXY(mx,-my)
            if(!pos){return}
            // Don't allow the brush to go beyond the other
            if(pos.theta >=self.brushEnd){return;}
            // dont drag beyond current chromosome
            if(pos.n!=self.brushN){return;}
            // set the new position
            g.select("#brushStart_" + cfg.containerid)      
                .attr("cx",function(d,i){
                    var r = cfg.radius;
                    //var n = self.brushN;
                    //var bp2Radians = self.configs[n].layout.bp2Radians;
                    //var theta = bp2Radians(pos.bp)
                    return cfg.h2+r*Math.cos(pos.theta-cfg.PI2);
                })
                .attr("cy",function(d,i){
                    var r = cfg.radius;
                    //var n = self.brushN;
                    //var bp2Radians = self.configs[n].layout.bp2Radians;
                    //var theta = bp2Radians(pos.bp)
                    return cfg.w2+r*Math.sin(pos.theta-cfg.PI2);
                })
            // update
            self.brushStart = pos.theta;
            self.brushStartBP = pos.bp;

            self.moveBrush(self.brushStart, self.brushEnd);
            
            if('undefined' !== typeof self.callbackObj) {
                self.doBrushCallback(self.brushN,self.brushStartBP, self.brushEndBP);
            }
        })
        .on("dragend", function(d) {
            self.doBrushFinishedCallback(self.brushN,self.brushStartBP, self.brushEndBP);
        });

    var dragEnd = d3.behavior.drag()
    .on("drag", function(d) {
        var mx = d3.mouse(this)[0] - self.layout.w2;
        var my = d3.mouse(this)[1] - self.layout.h2;
        var pos = self.posFromXY(mx,-my)
        if(!pos){return}
        // Don't allow the brush to go beyond the other
        if(pos.theta <= self.brushStart){return;}
        // dont drag beyond current chromosome
        if(pos.n!=self.brushN){return;}
        // set the new position
        g.select("#brushEnd_" + cfg.containerid)      
            .attr("cx",function(d,i){
                var r = cfg.radius;
                //var n = self.brushN;
                //var bp2Radians = self.configs[n].layout.bp2Radians;
                //var theta = bp2Radians(pos.bp)
                return cfg.h2+r*Math.cos(pos.theta-cfg.PI2);
            })
            .attr("cy",function(d,i){
                var r = cfg.radius;
                //var n = self.brushN;
                //var bp2Radians = self.configs[n].layout.bp2Radians;
                //var theta = bp2Radians(pos.bp)
                return cfg.w2+r*Math.sin(pos.theta-cfg.PI2);
            })
        // update
        self.brushEnd = pos.theta;
        self.brushEndBP = pos.bp;
        self.moveBrush(self.brushStart, self.brushEnd);
        if('undefined' !== typeof self.callbackObj) {
            self.doBrushCallback(self.brushN,self.brushStartBP, self.brushEndBP);
        }
    })
    .on("dragend", function(d) {
        self.doBrushFinishedCallback(self.brushN,self.brushStartBP, self.brushEndBP);
    });

    // create the elements
    this.startBrushObj = g.append("circle")
        .attr({
            'id': 'brushStart_' + cfg.containerid,
            'class': 'brushStart circularbrush',
            'cx': cfg.w2 + cfg.radius*Math.cos(this.brushStartRad()-cfg.PI2),
            'cy': cfg.h2 + cfg.radius*Math.sin(this.brushStartRad()-cfg.PI2),
            'r': 5
        })
        .call(dragStart);

    this.endBrushObj = g.append("circle")
        .attr({
            'id': 'brushEnd_' + cfg.containerid,
            'class': 'brushEnd circularbrush',
            'cx': cfg.w2 + cfg.radius*Math.cos(this.brushEndRad()-cfg.PI2),
            'cy': cfg.h2 + cfg.radius*Math.sin(this.brushEndRad()-cfg.PI2),
            'r': 5
        })
        .call(dragEnd);


}

linearChromosome.prototype.doBrushCallback = function(n,startBP, endBP) {
   var cfg = this.configs[n].layout;
    if( Object.prototype.toString.call( this.callbackObj ) === '[object Array]' ) { 
        for(var obj in this.callbackObj) {
            if(this.callbackObj.hasOwnProperty(obj)) {
                this.callbackObj[obj].update(startBP, endBP, { plotid: cfg.plotid } );
            }
        }
    } else {
    this.callbackObj.update(startBP, endBP, { plotid: cfg.plotid });
    }
}

linearChromosome.prototype.doBrushFinishedCallback = function(n,startBP, endBP) {
    var cfg = this.configs[n].layout;
    if( Object.prototype.toString.call( this.callbackObj ) === '[object Array]' ) { 
        for(var obj in this.callbackObj) {
            if(this.callbackObj.hasOwnProperty(obj)) {
                this.callbackObj[obj].update_finished(startBP, endBP, { plotid: cfg.plotid });
            }
        }
    } else {
        this.callbackObj.update_finished(startBP, endBP, { plotid: cfg.plotid });
    }
}


linearChromosome.prototype.moveBrush = function(startRad, endRad) {
    var g = this.g;
    var cfg = this.layout;
    this.brushArc
        .startAngle(startRad)
        .endAngle(endRad);

    d3.select('#polarbrush_' + cfg.containerid)
        .attr("d", this.brushArc);

    this.currentStart = startRad;
    this.currentEnd = endRad;
}

linearChromosome.prototype.moveBrushbyBP = function(n,startbp, endbp) {
    var cfg = this.configs[n].layout;

    var bp2Radians = cfg.bp2Radians;


    var startRad = bp2Radians(startbp);
    var endRad = bp2Radians(endbp);
    this.moveBrush(startRad,endRad);

    this.brushStart = startRad;
    this.brushStartBP = startbp;
    this.currentStart = startRad;
    this.currentEnd = endRad;
    this.brushN = n;
    d3.select("#brushStart_" + cfg.containerid)     
    .attr("cx", cfg.h/2 + ((cfg.radius)*Math.cos(startRad-cfg.PI2)))
    .attr("cy", cfg.h/2 + ((cfg.radius)*Math.sin(startRad-cfg.PI2)));

    this.brushEnd = endRad;
    this.brushEndBP = endbp;
    d3.select("#brushEnd_" + cfg.containerid)       
    .attr("cx", cfg.w2 + ((cfg.radius)*Math.cos(endRad-cfg.PI2)))
    .attr("cy", cfg.h2 + ((cfg.radius)*Math.sin(endRad-cfg.PI2)));


}

linearChromosome.prototype.hideBrush = function() {
    var cfg = this.layout;

    d3.select("#brushStart_" + cfg.containerid)
    .style("visibility", "hidden");

    d3.select("#brushEnd_" + cfg.containerid)
    .style("visibility", "hidden");

    d3.select('#polarbrush_' + cfg.containerid)
    .style("visibility", "hidden");
}

linearChromosome.prototype.showBrush = function() {
    var cfg = this.layout;

    d3.select("#brushStart_" + cfg.containerid)
    .style("visibility", "visible");

    d3.select("#brushEnd_" + cfg.containerid)
    .style("visibility", "visible");

    d3.select('#polarbrush_' + cfg.containerid)
    .style("visibility", "visible");
}

linearChromosome.prototype.update = function(startBP, endBP, params) {
    var n = this.brushN;
    this.moveBrushbyBP(n,startBP, endBP);
}

linearChromosome.prototype.update_finished = function(startBP, endBP, params) {
//    console.log("Thank you, got: " + startBP, endBP);
}



////////////////////////////////////////////////
//
// Utility functions
//
////////////////////////////////////////////////


linearChromosome.prototype.hideTrack = function(n,name) {
    var i = this.findTrackbyName(n,name);

    // We didn't find the track by that name
    if(i < 0) {
    return;
    }

    // Is it already not visible? Do nothing
    if(! this.configs[n].tracks[i].visible) {
    return;
    }

    switch(this.configs[n].tracks[i].trackType) {
    case "plot":
        this.removePlot(n,i);
        break;
    case "area-plot":
        this.removeAreaPlot(n,i);
        break;
    case "track":
        this.removeTrack(n,i);
        break;
    case "heatmap":
        this.removeTrack(n,i);
        break;
    case "stranded":
        this.removeTrack(n,i);
        break;
   // case "gap":
   //     this.removeGap(i);
   //     break;
   // case "glyph":
        // Do nothing for a glyph type, special case
        // but leave this as a placeholder for now
    //    break;
    default:
    // Do nothing for an unknown track type
    }
}

linearChromosome.prototype.showTrack = function(n,name) {
    var i = this.findTrackbyName(n,name);
    
    // We didn't find the track by that name
    if(i < 0) {
    return;
    }

    // Is it already visible? Do nothing
    if(this.configs[n].tracks[i].visible) {
        return;
    } else {
        this.configs[n].tracks[i].visible = true;
    }

    switch(this.configs[n].tracks[i].trackType) {
    case "plot":
        this.drawPlot(n,i, true);
        break;
    case "area-plot":
        this.drawAreaPlot(n,i, true);
        break;
    case "track":
        this.drawTrack(n,i, true);
        break;
    case "heatmap":
        this.drawTrack(n,i, true);
        break;
    case "stranded":
        this.drawTrack(n,i, true);
        break;
    //case "gap":
    //    this.drawGap(n,i, true);
    //    break;
    case "glyph":
        // Do nothing for a glyph type, special case
        // but leave this as a placeholder for now
        break;
    default:
    // Do nothing for an unknown track type
    }
}


linearChromosome.prototype.resize = function(newWidth){
    var main_cfg = this.layout;
    var main_g = this.g;
    var chroms = this.configs;
    var resize_ratio = newWidth / this.layout.radius / 2;

    this.layout.radius = this.layout.factor*Math.min(newWidth/2, newWidth/2);
    this.layout.w = newWidth;
    this.layout.w2 = newWidth / 2;
    this.layout.h = newWidth;
    this.layout.h2 = newWidth / 2;


    // resize the legends
    var legendContainer = d3.select(this.layout.container + '_legend')
        // set the new width so the legends are drawn at correct size
        .attr("width", newWidth+this.layout.ExtraWidthX) 
        .attr("height", "0px")
        .selectAll("*").remove()

    for(var n=0;n<chroms.length;n++){
        this.configs[n].layout.w=newWidth;
        this.configs[n].layout.w2=newWidth/2;
        this.configs[n].layout.h=newWidth;
        this.configs[n].layout.h2=newWidth/2;
        this.configs[n].layout.radius=this.layout.factor*Math.min(newWidth/2, newWidth/2);
        
        // move outer axes
        this.moveAxis(n);
        
        // now move each track
        for (var i = 0; i<this.configs[n].tracks.length;i++){
            switch(this.configs[n].tracks[i].trackType) {
            case "plot":
                var trackRadius = this.configs[n].tracks[i].plot_radius*resize_ratio;
                this.movePlot(n,i,trackRadius);
                break;
            case "area-plot":
                var trackRadius = this.configs[n].tracks[i].plot_radius*resize_ratio;
                this.moveAreaPlot(n,i,trackRadius);
                break;
            case "track":
                var inner = this.configs[n].tracks[i].inner_radius*resize_ratio;
                var outer = this.configs[n].tracks[i].outer_radius*resize_ratio;
                this.moveTrack(n,i, inner,outer);
                if(this.configs[n].tracks[i].showLegend){
                    this.addLegend(i)
                }
                break;
            case "heatmap":
                var inner = this.configs[n].tracks[i].inner_radius*resize_ratio;
                var outer = this.configs[n].tracks[i].outer_radius*resize_ratio;
                this.moveTrack(n,i, inner,outer);
                break;
            case "stranded":
                var inner = this.configs[n].tracks[i].inner_radius*resize_ratio;
                var outer = this.configs[n].tracks[i].outer_radius*resize_ratio;
                this.moveTrack(n,i, inner,outer);
                if(this.configs[n].tracks[i].showLegend){
                    this.addLegend(i)
                }
                break;
            //case "gap":
            //    this.drawGap(n,i, true);
            //    break;
            case "glyph":
                // Do nothing for a glyph type, special case
                // but leave this as a placeholder for now
                break;
            default:
            // Do nothing for an unknown track type
            }
        }
    }
    this.container
    .transition()
    .duration(1000)
    .attr("width", newWidth+this.layout.ExtraWidthX)
    .attr("height", newWidth+this.layout.ExtraWidthY)

    this.redrawBrush(this.brushN, this.currentStart, this.currentEnd);
}


////////////////////////////////////////////////
//
// Helper functions
//
////////////////////////////////////////////////
linearChromosome.prototype.findTrackbyName = function(n,name) {
    var tracks = this.configs[n].tracks;

    for(var i=0; i < tracks.length; i++) {
    if(tracks[i].trackName == name) {
        return i;
    }
    }

    return -1;
}

linearChromosome.prototype.findGlyphTypes = function(n,i) {
    var classes = [];

    if('undefined' == typeof this.configs[n].tracks[i].visItems) {
        this.configs[n].tracks[i].visTypes = [];
    }

    for(var j=0; j < this.configs[n].tracks[i].items.length; j++) {
        if(!this.configs[n].tracks[i].visTypes.contains(this.configs[n].tracks[i].items[j].type)) {
            this.configs[n].tracks[i].visTypes.push(this.configs[n].tracks[i].items[j].type);
            classes.push(this.configs[n].tracks[i].trackName + "_" + this.configs[n].tracks[i].items[j].type);
        }
    }
    this.configs[n].tracks[i].visClasses = classes.join(' ');
}

linearChromosome.prototype.maskGlyphTypes = function(n,i, types) {
    for(var j = this.configs[n].tracks[i].visTypes.length - 1; j >= 0; j--) {
        if(types.contains(this.configs[n].tracks[i].visTypes[j])) {
            this.configs[n].tracks[i].visTypes.splice(j, 1);
        }
    }
}

linearChromosome.prototype.posFromXY = function(x,y){
    // find the angle
    var theta = Math.PI/2 - Math.atan(y/x);
    if(x < 0) {
        // II & III quadrant
        theta = theta + Math.PI;
    }
    //console.log('theta',theta)
    var configs = this.configs;
    // now find the chromosome containing this angle
    var clicked = configs.map(function(c,n){
        return theta >=c.layout.startAngle && theta <= (c.layout.endAngle + c.layout.gapRadians)
    })
    var n = clicked.indexOf(true)
    if(n==-1){
        // clicked on unknown position
        return null;
    }
    var cfg = configs[n].layout
    var bp = Math.floor(cfg.bp2Radians.invert(theta))
    var bp = d3.min([cfg.trackSize,d3.max([0,bp])])
    //console.log({'n':n,'bp':bp,'theta':theta})
    return {'n':n,'bp':bp,'theta':theta}
}

Array.prototype.contains = function(obj) {
    var i = this.length;
    while (i--) {
        if (this[i] == obj) {
            return true;
        }
    }
    return false;
}


// If we're displaying a stranded track, calculate
// the inner radius depending on which strand the 
// gene is on.

function calcInnerRadius(inner, outer, strand) {
    if('undefined' == typeof strand) {
        return inner;
    } else if(strand == -1) {
        return inner;
    } else {
        return (inner+outer)/2;
    }
}

// If we're displaying a stranded track, calculate
// the outer radius depending on which strand the 
// gene is on.
    
function calcOuterRadius (inner, outer, strand) {
    if('undefined' == typeof strand) {
        return outer;
    } else if(strand == -1) {
        return (inner+outer)/2;
    } else {
        return outer;
    }
}

function calcRadBPfromXY (x,y,xScale) {
    var rad = Math.PI/2 - Math.atan(y/x);
    if(x < 0) {
        // II & III quadrant
        rad = rad + Math.PI;
    }
    return [rad,Math.floor(xScale.invert(rad))];
}


////////////////////////////////////////////////
//
// Export functionality
//
////////////////////////////////////////////////

// Allowed export formats are 'png' and 'svg'
// The extension will be added, just summply the base
// filename.

// Saving to raster format is dependent on FileSaver.js
// and canvg.js (which include rgbcolor.js & StackBlur.js),
// they must be loaded before circularplot.js

linearChromosome.prototype.savePlot = function(scaling=1, filename='plotname', format='png') {

    // First lets get the stylesheet
    //var sheetlength = stylesheetfile.length;
    var style = document.createElementNS("http://www.w3.org/1999/xhtml", "style");
    style.textContent += "<![CDATA[\n";
    for (var i=0;i<document.styleSheets.length; i++) {
        str = document.styleSheets[i].href;
        if(null == str) continue;

        //if (str.substr(str.length-sheetlength)==stylesheetfile){
        var rules=null;
        try {
            if(document.styleSheets[i].cssRules) {
                rules = document.styleSheets[i].cssRules;
            } else if (document.styleSheets[i].rules) {
                rules = document.styleSheets[i].rules;
            }
        } catch {
            // no css rules or cannot be read
        }        


        if(rules) {
            for (var j=0; j<rules.length;j++){
                style.textContent += (rules[j].cssText + "\n");
            }
        }
        //break;
        //}
    }
    style.textContent += "]]>";

    // Now we clone the SVG element, resize and scale it up
    var container = this.layout.container.slice(1);
    var containertag = document.getElementById(container);
    var clonedSVG = containertag.cloneNode(true);
    var svg = clonedSVG.getElementsByTagName("svg")[0];

    // Remove drag-resize shadow element
    var tags = svg.getElementsByClassName("dragbar-shadow")
    for(var i=0; i<tags.length; i++) {
    if(tags[i].getAttributeNS(null, "name") === name) {
        tags[i].parentNode.removeChild(tags[i]);
        }
    }

    // Remove the brush if it's on the chart
    var tags = svg.getElementsByClassName("circularbrush")
    for(var i=tags.length-1; i>=0; i--) {
    //  if(tags[i].getAttributeNS(null, "name") === name) {
        tags[i].parentNode.removeChild(tags[i]);
        //        }
    }

    // Remove the move croshairs if on the chart
    var tags = svg.getElementsByClassName("move_circularchart")
    for(var i=tags.length-1; i>=0; i--) {
    //  if(tags[i].getAttributeNS(null, "name") === name) {
        tags[i].parentNode.removeChild(tags[i]);
    //        }
    }

    // We need to resize the svg with the new canvas size
    svg.removeAttribute('width');
    svg.removeAttribute('height');
    svg.setAttribute('width', (this.layout.w+this.layout.ExtraWidthX)*scaling);
    svg.setAttribute('height', (this.layout.h+this.layout.ExtraWidthY)*scaling);

    // Update first g tag with the scaling
    g = svg.getElementsByTagName("g")[0];
    transform = g.getAttribute("transform");
    g.setAttribute("transform", transform + " scale(" + scaling + ")");

    // Append the stylehsheet to the cloned svg element
    // so when we export it the style are inline and 
    // get rendered
    svg.getElementsByTagName("defs")[0].appendChild(style);

    // Fetch the actual SVG tag and convert it to a canvas
    // element
    var content = clonedSVG.innerHTML.trim();

    if(format == 'svg') {
        var a = document.createElement('a');
        a.href = "data:application/octet-stream;base64;attachment," + btoa(content);
        a.download = filename + ".svg";
        a.click();

    } else if(format == 'png') {
        var canvas = document.createElement('canvas');
        canvg(canvas, content);

        // Convert the canvas to a data url (this could
        // be displayed inline by inserting it in to an 
        // <img> tag in the src attribute, ie
        // <img src="'+imgData+'">
        var theImage = canvas.toDataURL('image/png');

        //img = document.createElement("img")
        //img.src = theImage;
        //document.getElementsByTagName("body")[0].appendChild(img)
        
        //window.location = theImage
        // Convert to a blob
        var blob = this.dataURLtoBlob(theImage);

        // Prompt to save
        saveAs(blob, filename);
    }
}

// Saving to raster format is dependent on FileSaver.js
// and canvg.js (which include rgbcolor.js & StackBlur.js),
// they must be loaded before circularplot.js

linearChromosome.prototype.saveRaster = function(scaling, filename, stylesheetfile) {
    // First lets get the stylesheet
    var sheetlength = stylesheetfile.length;
    var style = document.createElementNS("http://www.w3.org/1999/xhtml", "style");
    style.textContent += "<![CDATA[\n";
    for (var i=0;i<document.styleSheets.length; i++) {
    str = document.styleSheets[i].href;
    if(null == str) continue;

    if (str.substr(str.length-sheetlength)==stylesheetfile){
            var rules = document.styleSheets[i].rules;
            for (var j=0; j<rules.length;j++){
        style.textContent += (rules[j].cssText + "\n");
            }
            break;
        }
    }
    style.textContent += "]]>";

    // Now we clone the SVG element, resize and scale it up
    var container = this.layout.container.slice(1);
    var containertag = document.getElementById(container);
    var clonedSVG = containertag.cloneNode(true);
    var svg = clonedSVG.getElementsByTagName("svg")[0];

    // We need to resize the svg with the new canvas size
    svg.removeAttribute('width');
    svg.removeAttribute('height');
    svg.setAttribute('width', this.layout.w*scaling +  this.layout.TranslateX*scaling);
    svg.setAttribute('height', this.layout.h*scaling +  this.layout.TranslateY*scaling);

    // Update first g tag with the scaling
    g = svg.getElementsByTagName("g")[0];
    transform = g.getAttribute("transform");
    g.setAttribute("transform", transform + " scale(" + scaling + ")");

    // Append the stylehsheet to the cloned svg element
    // so when we export it the style are inline and 
    // get rendered
    svg.getElementsByTagName("defs")[0].appendChild(style);

    // Fetch the actual SVG tag and convert it to a canvas
    // element
    var content = clonedSVG.innerHTML.trim();
    var canvas = document.createElement('canvas');
    canvg(canvas, content);

    // Convert the canvas to a data url (this could
    // be displayed inline by inserting it in to an 
    // <img> tag in the src attribute, ie
    // <img src="'+imgData+'">
    var theImage = canvas.toDataURL('image/png');

    // Convert to a blob
    var blob = this.dataURLtoBlob(theImage);

    // Prompt to save
    saveAs(blob, filename);

}

linearChromosome.prototype.dataURLtoBlob = function(dataURL) {
  // Decode the dataURL    
  var binary = atob(dataURL.split(',')[1]);
  // Create 8-bit unsigned array
  var array = [];
  for(var i = 0; i < binary.length; i++) {
      array.push(binary.charCodeAt(i));
  }
  // Return our Blob object
  return new Blob([new Uint8Array(array)], {type: 'image/png'});
}