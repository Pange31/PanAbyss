# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/).

---

## [In progress]
### Added
- Mapping functionality.
- New layouts: 
  - reference layout allows to visualize a reference path in a linear way
  - linear layout allows to choose the best reference as a linear path

### Changed
- GFA loading: performance upgrade and requires less memory to allow large pangenome with smaller configuration.
- GFA loading: it is now possible to load a zipped gfa file (gfa.gz).


### Fixed
- Annotation loading: chromosome named like chr_x was transformed into _x, this has been fixed and the chromosome is named x.
- Update reset data functionality to be more portable.


## [1.6.1]
### Added
- 

### Changed
- Annotations display: the reference genome has been added.
- 
### Fixed
- 


## [1.6.0]
### Added
- 

### Changed
- Neo4j data directories moved => data/data, data/logs and data/plugins moved into data/database directory
- No user used to launch docker compose to improve compatibility with external SSD
- Deactivate neo4 authentification
- 
### Fixed
- 


## [1.5.0]
### Added
- Highlight selected region on the graph in the shared regions discovery page (double click on a region)
- Add rooting on phylogenetic tree page
- Add coloration on phylogenetic tree page

### Changed
- Slider in shared regions discovery to filter nodes by pvalue (filter by pval from 1 to 10^-10) or size (filter from 1 to 1000)
- Use docker compose instead of docker to launch neo4j db
- Annotations loading: exclude large region like chromosome
- Phylogenetic page design

### Fixed
- Node and edge information display
- Remove 0 size nodes from shared regions discovery
- Remove sequence display in shared regions discovery when launching a new search
- New design for get sequence functionality in shared regions discovery page
- Improve zoom stability
- Avoid to reload annotation with same name


### Removed

## [1.4.1]
### Added
- Possibility to ignore a set of haplotypes in shared region discovery page
- Switch to manhattan plot in shared region discovery
- Filtering nodes by size or p-value in shared region discovery

### Changed
- 

### Fixed
- Zoom on a single node
- If multiple colored annotations are on the same link they are all displayed

### Removed


## [1.4.0]
### Added
- Checkbox to display nodes names
- Add the fasta downloading in sequence page
- Add the weighted option for local tree computation
- Add exon and transcripts information when clicking on a node
- Add p-value and score in the shared discovery regions page
- Add nodes size scale on home page
- Option for launch.sh script to generate csv import files from gfa files without GUI
- Add filter on find region discovery page
- Add a parameter to block or limit shared region discovery (for server purpose)
- Add a script for systemd configuration.
- Add a cache system.
- Add selection / coloration of genes label.
- Add the possibility to create import files or database on a cluster with apptainer

### Changed
- Gradient color and node size reference in the legend
- Round rectangle used for nodes instead of circle (configurable)
- Graph compression: option to compress only nodes whose flow exceeds a theshold
- Max nodes to get from database and max nodes to visualize are in conf file and can be changed locally on the about page.

### Fixed
- GFF annotation loading correction: the last annotation of each chromosome was associated to the next chromosome.
- Fix on the zoom functionality: when the reference genome was not present in the selection the zoom wasn't work.

### Removed


## [1.3.0]
### Added
- Store result of shared region discovery and phylogenetics in a sqlite database
- Add a limitation for shared regions discovery in conf file
- Progression bar in shared region discovery
- Add the version of PanAbyss in the about page

### Changed
- Performance improve in shared region discovery
- Change in method for retrieving annotations in shared region discovery
- Parameter the size of region where annotations are searched in the shared regions discovery page


### Fixed
- For server mode: update the multi-user functionnality

### Removed


## [1.2.0]
### Added
- Add warning message if annotation file has no common chromosome with graph
- Add legend in the visualization panel
- Add a graph for shared nodes discovery page

### Changed
- Performance update to load big annotation files
- Time consuming processes have been modified to be asynchron : shared regions discovery, global tree computation, database and annotations loading

### Fixed
-

### Removed
- 


## [1.1.0]
### Added
- Add full name in annotations
- Add a slider to set colored paths size
- Add a preset layout to allow to display more nodes if required
- Add graph compression: compact simple nodes with only one predecessor and one successor

### Changed
- Update the style of sequence output in the Shared regions discovery
- Displayed Nodes size
- Gene search has been replaced by a feature search: it is possible to select the feature to search and its value
- Add a column to get sequence into shared region discovery page
- Performance update when displaying graph of large diversity

### Fixed
-

### Removed
- 

---