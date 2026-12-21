import React, {
  useState,
  useEffect,
  useCallback,
  useContext,
  useMemo
} from 'react';
import Grid from '@material-ui/core/Grid';
import Tabs from '@material-ui/core/Tabs';
import Tab from '@material-ui/core/Tab';
import Typography from '@material-ui/core/Typography';
import Tooltip from '@material-ui/core/Tooltip';
import IconButton from '@material-ui/core/IconButton';
import Button from '@material-ui/core/Button';
import AddIcon from '@material-ui/icons/Add';
import DeleteIcon from '@material-ui/icons/Delete';
import CopyIcon from '@material-ui/icons/FileCopy';

import {SchemaContext, SchemaProvider} from './schema-context';

import {Script, Job} from '../polyphemus';
import AddModel from './add-model';
import { AttributeName, useFormComponentStyles, DefaultItem, IdentifierMatch, FormModel, Config, Model } from './form-components';

const SUPPORTED_ATTRIBUTE_TYPES = ['boolean', 'float', 'integer', 'string']

const SCRIPT_ITEMS = {
  attribute_name: AttributeName,
  identifier_match: IdentifierMatch,
  value: DefaultItem
};

const BulkAttributeScript = ({
  script,
  num,
  update,
  copy,
  modelName,
  projectName
}: {
  script: Script;
  num: number;
  update: (newScript: Script | undefined) => void;
  copy: () => void;
  modelName: string;
  projectName: string;
}) => {
  const classes = useFormComponentStyles();

  const handleUpdate = useCallback(
    (newScript: Script | undefined) => {
      update(newScript);
    },
    [update]
  );
  const {schema} = useContext(SchemaContext);

  useEffect(() => {
    if (Object.keys(script).length==0) {
      const defaultScript = {
        attribute_name: '',
        identifier_match: '',
        value: '',
      };
      handleUpdate(defaultScript)
    }
  }, [])

  const all_fields = Object.keys(schema?.definitions?.bulk_attribute_script?.properties || {});

  return (
    <Grid className={classes.script} container direction='column'>
      <Typography className={classes.number}>{num}</Typography>
      <Grid
        container
        item
        className={classes.script_header}
        alignItems='center'
      >
        <Grid item className={classes.attribute_name} xs={10}>
          {`Set '${script['attribute_name'] || 'attribute_name'}' to '${script['value'] || 'value'}' for records with an identifier matching the regex '${script['identifier_match'] || 'identifier_match'}'.`}
        </Grid>
        <Grid item xs={2}>
          <Grid container justify='flex-end'>
            <Tooltip title='Copy script'>
              <IconButton onClick={copy}>
                <CopyIcon fontSize='small' />
              </IconButton>
            </Tooltip>
            <Tooltip title='Delete script'>
              <IconButton onClick={() => update(undefined)}>
                <DeleteIcon fontSize='small' />
              </IconButton>
            </Tooltip>
          </Grid>
        </Grid>
      </Grid>
      <Grid className={classes.script_items}>
        {
          all_fields.map(
            (field_name, i) => {
              const value = script[field_name] || '';
              const InputComponent = (SCRIPT_ITEMS[field_name as keyof typeof SCRIPT_ITEMS] || SCRIPT_ITEMS) as any;
              return <Grid alignItems='center' key={i} item container>
                <Grid item xs={3}>{field_name}</Grid>
                <Grid item xs={9}>
                  <InputComponent
                    projectName={projectName}
                    modelName={modelName}
                    type={SUPPORTED_ATTRIBUTE_TYPES}
                    value={value}
                    script={script}
                    update={ (v:any) => handleUpdate({ ...script, [field_name]: v }) }
                    classes={classes}
                  />
                </Grid>
              </Grid>
            }
          )
        }
      </Grid>
    </Grid>
  );
};

const BulkAttributeForm = ({
  config,
  project_name,
  job,
  update
}: {
  project_name: string;
  config: Config;
  job: Job | undefined;
  update: (config: Config) => void;
}) => {
  const classes = useFormComponentStyles();

  const {setSchema} = useContext(SchemaContext);

  useEffect(() => {
    if (job) setSchema(job.schema);
  }, [job]);

  const configModels = config.models || {};

  const modelNames = Object.keys(configModels).sort();

  const [tab, setTab] = useState(0);

  const modelName = modelNames[tab];
  const [showAddModel, setShowAddModel] = useState(false);

  const handleUpdateModel = useCallback(
    (modelConfig: Model | undefined) => {
      let c = {...config, models: { ...configModels, [modelName]: modelConfig} };
      if (modelConfig === undefined) delete c.models[modelName];

      update(c as Config);
    },
    [config, modelName, update]
  );

  const modelConfig = configModels[modelName];

  return (
    <Grid container className={classes.form} direction='column'>
      <Grid item container className={classes.tabs} direction='row-reverse'>
        <Grid item className={classes.tab_scroll} justifyContent='flex-start'>
          <Tabs
            variant='scrollable'
            indicatorColor='primary'
            scrollButtons='auto'
            value={tab}
            onChange={(e, tab) => setTab(tab)}
          >
            {modelNames.map((modelName) => (
              <Tab label={modelName} key={modelName} />
            ))}
          </Tabs>
        </Grid>
        <Grid item container className={classes.tab_buttons} alignItems='stretch'>
          <Tooltip title='Add model'>
            <Button onClick={() => setShowAddModel(true)} startIcon={<AddIcon/>}>
              Add Model
            </Button>
          </Tooltip>
        </Grid>
      </Grid>
      <Grid item className={classes.tab_pane}>
        {modelName != undefined && (
          <FormModel
            key={modelName}
            modelName={modelName}
            projectName={project_name}
            bucketName=''
            config={modelConfig}
            update={handleUpdateModel}
            FormScript={BulkAttributeScript}
          />
        )}
      </Grid>
      <AddModel
        open={showAddModel}
        close={() => setShowAddModel(false)}
        update={ model_name => update({...config, models: { ...configModels, [model_name]: { scripts: [] } } })}
        excludeModels={Object.keys(config)}
      />
    </Grid>
  );
};

const BulkAttributeFormProvider = (props: any) => (
  <SchemaProvider>
    <BulkAttributeForm {...props} />
  </SchemaProvider>
);

export default BulkAttributeFormProvider;
