# Using the Build helper to create the ssm package
### GDPS version


 1- Create the bh config file under `/home/$USER/.bh/bh.conf`, and add the following
  ```
[env]
BH_MAIL_INCLUDE_REPORT=yes
BH_REPORT_TYPE=html
BH_MAIL_RECIPIENTS=youremail@canada.ca
```
more details about the build helper can be found at
```
https://portal.science.gc.ca/confluence/display/SCIDOCS/bh+-+Build+Helper+User+Guide+1.3#bh-BuildHelperUserGuide1.3-PackageBuilder
```
2- Load the ssm package containing the build helper
```
   . ssmuse-sh -x main/opt/bh/bh-1.3
   export BH_PROFILE=eccc
```
3- Clone the surface_oa repository
```
cd ~/.suites
git clone https://gitlab.science.gc.ca/surface/surface_oa local_suite_name
cd local_suite_name
```
the gdps is the master branch
```
hpcr4-in !% git branch 
* master
```

4- Edit the makefile with the new ubuntu and compiler versions

for example to use ubuntu-18.04-skylake-64, add the following to the header of the makefile
```
ifeq ($(ORDENV_PLAT),ubuntu-18.04-skylake-64)
   COMPILE=s.compile -src
   LIBRMN=-librmn rmn_019.1
   FFLAGS="-fp-model source $(MY_FFLAGS)"
   OPT_LEVEL=
   all: ubuntu-18.04-skylake-64
endif

ubuntu-18.04-skylake-64:
        . r.env.dot --arch skylake ;\
        . r.load.dot eccc/mrd/rpn/code-tools/01.1 ;\
        . r.load.dot comm/eccc/all/opt/intelcomp/intelpsxe-cluster-19.0.3.199 ;\
        . r.load.dot eccc/mrd/rpn/libs/19.1 ;\
        make libsfc64 ;\

```

5- Edit the file bh-surface_oa.py
In bh-surface_oa.py, you should see 
`environ["BH_PULL_SOURCE_GIT_BRANCH"] = "SURFV4.6.2"`

but since you are going to change the makefile and bh-surface_oa.py file, you should replace the above line with
```
`environ["BH_PULL_SOURCE_GIT_BRANCH"] = "SURFV4.6.3"`
```

6- Compile the code for a test and clean up afterwards

   ` you are going to get lots of warnings!`
```
   make 
   
   If the code was compiled successfully 
   
   make clean (this will remove the object files)
   make distclean (this will remove the executables)
```

7- Commit the changes and tag this version
```
git status (you should see only the two files as modified files)
git add bh-surface_oa.py makefile
git commit -m "Version migrated to ????? "  (or some other comment)

git tag SURFV4.6.3  (this must match the tag set in bh-surface_oa.py)
   (or)
git tag -a SURFV4.6.3 -m 'Tagging version compiled on ????'

then you can push the changes to the remote repository

git push origin master     (push the branch)
git push origin SURFV4.6.3 (push the new tag)
```
8- Run the build helper script
```
./bh-surface_oa.py -p ubuntu-18.04-skylake-64 -m intelpsxe-cluster-19.0.3.199 --local
```
This creates the tar file (ssm package):

`surface-oa_SURFV4.6.3-intelpsxe-cluster-19.0.3.199_ubuntu-18.04-skylake-64.ssm`

9- Create and publish the ssm domain using driver.ksh
 - Publish in a local directory first for a test
 ```
 mkdir -p ~/.suites/local_suite_name/SURFV4.6.3 (or another location)
 cd  ~/.suites/local_suite_name/SURFV4.6.3
 cp ../surface-oa_SURFV4.6.3-intelpsxe-cluster-19.0.3.199_ubuntu-18.04-skylake-64.ssm .
 scp gpsc-in:/space/group/eccc_cmds/project/slib800/ssm/ssm_cmde_repository/surface-oa/SURFV4.6.2/driver.ksh .
 ```
 
    modify the driver.ksh 
 ```
 VERSION=SURFV4.6.3
 SOURCE=../${VERSION}
 COMPILER=intelpsxe-cluster-19.0.3.199
 PLATFORM=ubuntu-18.04-skylake-64
 DIR=~/.suites/local_suite_name/SURFV4.6.3
 `remove -u ${SOURCE} from the ssm install command`
 ```
 - run `./driver.ksh` and REMOVE write permission for newly created directory to freeze the published package. this will install and publishes the package under `~/.suites/local_suite_name/SURFV4.6.3`
 
```
$ ls ~/.suites/local_suite_name/SURFV4.6.3
base  intel-2016.1.156  master
```

 - Loading the ssm package
 
```
. ssmuse-sh -d  ~/.suites/local_suite_name/SURFV4.6.3/base
$ which sfc.oafyl
```

# RDPS version

Everything will be the same as the GDPS version except the name of the branch and the tag

- RDPS BRANCH/TAG

```
cd ~/.suites
git clone https://gitlab.science.gc.ca/surface/surface_oa local_suite_name
cd local_suite_name
git checkout rdps
git branch  (you should be in rdps)
git tag -l (you should see the latest RDPS tag RSURFv1.1.2. So the new changes should be tagged as RSURFv1.1.3)
```

